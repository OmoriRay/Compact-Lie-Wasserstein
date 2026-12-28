# Compact-Lie-Wasserstein v4.0.0

**Sharp Wasserstein bounds from character moments on compact Lie groups**

omoriray | 2026-12-29

[Public preprint](paper/main.pdf) | [Submission PDF](paper/tlms-submission.pdf)

December 29, 2026 (v4.0.0) | 45 pages per edition

## Results for compact Lie groups

Section 10 treats the full irreducible spectrum at tolerance
$|\lambda(\overline{\chi_\pi})|\le\eta d_\pi^\alpha$.
All rates are sharp up to constants as $\eta$ tends to zero.

- **Theorem D** takes $r$ to be total rank, including the central torus,
  and $m$ the positive root count. Set $D=r+2m$, $s=r+2m\alpha$,
  $H=\eta^{2/(D+s)}$ and $L=\log(2/\eta)$. For a connected group
  with positive-dimensional center the worst orbital rates are

| Regime | Below the critical order | At the critical order | Above the critical order |
| --- | --- | --- | --- |
| $s>2$, critical order $s$ | $\eta^{2/s}$ | $\eta^{2/s}L^{1/s}$ | $H^{1+D/p}$ |
| $s=2$, critical order 2 | $\eta\sqrt L$ | $\eta\sqrt L$ | $H^{1+D/p}$ |

  On the circle the uniform rate is $\eta\min(p,L)$, including infinity.
  For $\mathrm U(n)$ one has $D=n^2$ and $s=n+n(n-1)\alpha$.
- **Theorem E** optimizes the probability of displacement above $a$
  separately at each threshold. Up to constant rescaling of thresholds,
  the profile is $\eta^2 a^{-s}$ from $\eta^{2/s}$ to $H$ for $s>1$.
  On $\mathrm{SU}(2)$ and $\mathrm{SO}(3)$ at $\alpha=0$ it is
  $(\eta^2/a)(1+\log\min\{a/\eta^2,\eta/a^2\})^2$ for
  $\eta^2\le a\le\sqrt{\eta}$. The two log arguments agree at $a=\eta$.
  On the circle it is $(\eta^2/a)(1+\log(a/\eta^2))^2$ from $\eta^2$
  to $\eta L$. For $s\le2$ a single coupling cannot
  attain the whole upper profile with its cutoff. Theorem E also gives
  sharp simultaneous bounds on the expected squared excess at $s=2$
  and the expected excess on the circle.
- **Theorem F** includes disconnected groups. At prescribed component
  discrepancy $\Delta$, take the maximum with $\Delta^{1/p}$ for
  costs and with $\Delta$ for tails. If the identity component has a
  positive-dimensional central torus and there are $l$ components, normalized moments exclude
  every finite sample for $\eta<1/(2l-1)$. A positive-dimensional
  center of the full group excludes them for every $\eta<1$.
- **Theorem G** separates scalar and traceless Fourier errors on connected
  nonabelian groups. Their larger budget determines the sharp group rate.
  Translated conjugate perturbations have exactly Haar class law and
  realize the lower bound from the traceless budget alone.

## Semisimple groups, joint characters and applications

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
- **Theorem C** treats joint characters on compact connected groups at
  $\alpha=1$. Let $D'\ge2$ be the dimension after dividing out the
  common kernel, $k'$ the maximum real differential rank and
  $H_k=\eta^{2/(D'+k')}$. For $D'>2$ one coupling has cutoff $O(H_k)$
  and tail $O(\min\{1,\eta^2 a^{-D'}\})$. A single smooth law forces the
  matching tail up to threshold constants for $\eta^{2/D'}\le a\le H_k$.
  On semisimple products each $N\ge C_{K,T}/\eta$ suffices for one
  equal-weight sample for a fixed observation, including projections
  that ignore entire factors.
- The image rates below, at and above $D'>2$ are $\eta^{2/D'}$,
  $\eta^{2/D'}L^{1/D'}$ and $H_k^{1+k'/p}$. For $D'=2$ the last
  formula still applies above two, while $1\le p\le2$ costs
  $\eta\sqrt L$. Here the upper tails require separate couplings.
  Section 8 gives the trace and separating joint rates for $\mathrm U(n)$
  and $S^1\mathrm{USp}(2g)$, and a local criterion for smooth maps.
- Section 9 gives finite-field upper bounds for hyper-Kloosterman sums
  and moving hyperelliptic Jacobians. Joint observations at the same
  parameter may include partial Frobenius coefficients for distinct
  polynomials with shared roots or repeated genera.

Both TeX files are byte-identical. omoriray is the sole responsible
author. Section 1.2 describes how OpenAI and Gemini assisted with
mathematical research, drafting, proof review, and computational checks.

## Verification

Run from the repository root with Python 3.11+ and Node.js 22+.

```sh
python -B scripts/verify_certificates.py
python -B scripts/verify_reductive.py
python -B scripts/verify_v4.py
node .github/check.mjs
```

The Node command runs all three suites. No third-party Python or Node
packages are needed. Exact tests cover exponents, critical sums, moving
cell counts, quotas, transfers, walk branches, and coefficient minors
through genus eight. Other checks include 115 transition comparisons,
Weyl mass slopes, induced matrices, and finite-field traces. The program
specifies tolerances for floating-point tests. These deterministic
examples supplement the proofs for the full character spectrum.

The independent Section 10 suite checks 26,151 exact cases and rejects
98 in-memory changes to the printed formulas and table entries. It uses
integer and rational arithmetic for root reflections, Weyl dimensions,
central congruences, tail balances, packet counts, finite matching,
component bounds and traceless examples. The v4 suite adds
7,030 exact cases and 52 rejected mutations covering rank-one shells
and packets, joint exponents and Hessians, sampling margins, center
counts, the central image table and delayed transfers. These are finite checks.
The paper uses standard Lie theory and cited arithmetic theorems.
No proof assistant was used.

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
