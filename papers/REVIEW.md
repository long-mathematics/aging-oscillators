# Aging oscillators, dissipation and observation

Internal mathematical review · 25 December 2026 · [Overview](../README.md) · [Checksums](SHA256SUMS)

Papers I–VI consolidate eight working manuscripts. The theorem numbers below refer to the consolidated papers. The linked calculation notes retain the numbering of their original drafts.

**Assessment of I–VI.** These six papers passed the internal checks described below. These are primarily AI-generated papers. The contributor reports that no part has been checked and understood by a human. The checks give neither formal verification nor external peer review. The priority search identifies close antecedents and leaves open the possibility of earlier results.

## I. Scalar connection

[Paper I](I.pdf) · [Calculation notes](../AUDIT.md) · [Rational certificate](../check_aging.py) · [Independent calculations](../audit_checks.py)

The distinction between one and two moments matters. The Volterra integral for the bounded solution needs the first moment. A solution with prescribed affine intercept needs the stronger weight. At the endpoint where three times the tail slope equals two, integration of the slope error for a power tail already diverges logarithmically. The proof separates propagation to the initial endpoint from matching on the tail. The sign of the Liouville shear, determinant, phase lift at the Bessel zeros and the first root variation give independent consistency tests. The rational bracket concerns the printed numerical data in Krisner and Troy, without any inference about unreported precision.

The leading quarter phase, the power-tail order, the pole of the scattering length and rational-order Bessel nonvanishing are prior results. The comparison with [Liverts and Barnea](https://arxiv.org/abs/1104.3680) and [Kostenko and Teschl](https://arxiv.org/abs/1205.5049) concerns the error for both columns when the order can change. The critical logarithmic weight in the latter paper fails for the nonexponential stretched family. The recent Schanuel comparisons are explicitly conditional. No claim of transcendence for the logarithmic gap is made.

## II. Sampling and reversal

[Paper II](II.pdf) · [Part A checks](../AUDIT-SAMPLING.md) · [Part B checks](../AUDIT-UNIVERSALITY.md) · [Sampling code](../check_sampling.py) · [General laws](../check_universality.py)

The change of angle must be identical on both shots at the moving midpoint. Its positive angular derivative and translation by a half-turn preserve the exact level equation. Theorem B.2.2 controls finitely many derivatives at a time. Interpolation on the logarithmic scale in B.3.1 uses a larger derivative budget than the final test. For integer exponents the leading polynomial vanishes upon differentiation. The surviving inverse-log term loses one power of the argument and two logarithms. Distinct leading powers still separate the active frequencies. The independent bound uses [Heath-Brown, Theorem 1](https://arxiv.org/abs/1601.04493).

The reversal calculation treats bounded and unbounded phase variation inside a candidate window separately. Truncation at the two endpoints loses at most two windows even if the total measure tends to zero. The locked example tests the need for a phase hypothesis. The density under a uniform angle is classical. The issue here is deterministic sampling at the exact resonances of a different spring.

[Krisman, Lemma 2.2 and Section 7](https://hexagonmath.org/2612.00579v1) supplies the product lemma and the single-order elimination precedent. Theorem B.8.1 groups distinct positive algebraic arguments, so the exponential parts separate even when orders vary. The specialized determinant constraints have dimension three per block. Projection onto first-row ratios is dominant. The odd character bound uses a formal distribution space before mapping to gamma values. The resulting count applies to arguments, with no assertion that the bound is attained. Numerical relation ranks were checked for denominators 3 through 36.

## III. Escape and speed

[Paper III](III.pdf) · [Return checks](../AUDIT-MATRIX.md) · [Geometry checks](../AUDIT-GEOMETRY.md) · [Matrix code](../check_matrix.py) · [Geometry code](../check_geometry.py)

The variational count uses strict crossings and excludes equality at the launch point. In A.3 the pole comes from the derivative on the kernel of the bounded block. The reduction-of-order integral grows linearly under a first moment alone. A coordinate zero need not be a return. In B.1 the no-return assumption precedes the Riccati estimate. The three examples in B.2 separately test limiting velocity, limiting speed without limiting direction and zero limiting speed. The overlapping-interval criterion independently gives ranks one, one and zero.

The questions in [Krisner and Troy, p. 340](https://doi.org/10.3934/dcds.2025102) are broad. The statements here concern the specified undamped symmetric setting. [Aktosun, Klaus and Weder, Propositions 5.6–5.7](https://arxiv.org/abs/1105.1794) cover the bounded zero-energy kernel. The variational count, principal-solution theory and Riccati comparison all have predecessors.

## IV. Coupled connection

[Paper IV](IV.pdf) · [Geometry checks](../AUDIT-GEOMETRY.md) · [Code](../check_geometry.py)

The Sylvester inverse divides by sums of positive frequencies. Coincidence inside a single sign sector causes no singularity. Differentiating the transport can cost one frequency factor, canceled by the integration-by-parts primitive. The positive-side majorant requires a strict slope bound below two thirds. The threshold calculation uses a symmetric chart and a Schur complement whose derivative on the kernel is positive definite. It controls a cluster with multiplicity, without asserting that a multiple crossing remains unsplit.

[Fulling](https://doi.org/10.1063/1.522592) and [Bösch, Fichtner and Serra-Garcia](https://doi.org/10.1103/PhysRevB.110.064307) give important coupled adiabatic precedents. The question here is how the transported state connects to affine data on one common vanishing scale. Degenerating relative stiffness remains outside the estimate.

## V. Fixed-signal stability

[Paper V](V.pdf) · [Proof checks](../AUDIT-EXCITATION.md) · [Code](../check_excitation.py)

The mixed inner product converges. Projecting a residual against solutions launched arbitrarily late identifies the two spaces of trajectory classes. An invertible prefix is necessary. For successive contractions, the gap controls the squared sines of the angles between consecutive singular directions. A finite sum leaves a surviving trajectory. Exterior powers yield the rank test. An unfinished adaptive block requires its own case. The obstruction applies to a nonnegative series with prescribed finite look-ahead. It does not preclude an adaptive rule with memory.

[Barabanov and Ortega, Remark R7](https://doi.org/10.1016/j.sysconle.2017.09.005) motivates the fixed-signal question. Their Remark R3 and footnote 4 report Praly's earlier sufficient estimate, cited here through their description. [Chitour, Mason and Prandi, Theorem 1.5](https://arxiv.org/abs/2006.02935) quantifies over a class defined by excitation bounds. [Szwarc and Świderski](https://doi.org/10.4064/sm216-3-3) already cover relaxation independence for rank-one projections in the stated nonsingular range. The universal additive class and a distance for one fixed signal have different quantifiers.

## VI. Quantitative loss

[Paper VI](VI.pdf) · [Proof checks](../AUDIT-EXCITATION.md) · [Code](../check_loss.py)

The Robin boundary term in the scalar square determines the factor 2.093069066. Optimizing two independent observations alone would leave a gap. In the common-start construction the accumulated error is smaller than the initial squared separation while the later losses dominate the seed loss. Both limiting ratios were tested. The example with identical Gramians rules out a general multiplicative comparison of logarithmic rates. The singular-gap chain estimate requires small pair losses for the sharp asymptotic constants.

[Duarte and Klein, Proposition 4.5](https://arxiv.org/abs/1507.02967) is an antecedent for the adjacent-product comparison. [Hante, Sigalotti and Tucsnak](https://arxiv.org/abs/1108.4327) treat intermittent damping. The Hilbert space argument identifies closures, and strong decay must be distinguished from norm decay. Changes of the regressor and additive errors in observations are separate questions. The pulse construction uses finitely many moment constraints and imposes no bandwidth cutoff.

## VII. Moving windows and intermittent observation

[Paper VII](VII.pdf) · [Adversarial audit and priority comparisons](../AUDIT-OBSERVATION.md) · [Checks](../check_observation.py)

Two Plancherel calculations give the same Euclidean lower bound. The second uses a heat-smoothed window for the interior analytic value. The real-time estimate still uses a compactly supported window. For waves the time Fourier transform of a cut-off velocity lies in the operator domain, even when the velocity at each instant has only one spatial derivative. Integrating both dissipations proves integrability of the full energy. A family of low-frequency shells tests sharpness at zero mass.

Paper VII passed the internal audit. The contributor declared primarily AI-generated text and no parts checked and understood by a human. The checks include direct numerical integration of the time cutoff identity at zero and five nonzero frequencies. No external review or formal verification is claimed.

Hexagon received **2612.07742** on 25 December 2026 at 11:16 UTC under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Both the private preview and the submitted PDF compiled successfully. The receipt showed the paper awaiting moderator review. This records submission only.

The single file `main.tex` in [VII.zip](VII.zip) is byte-identical to [VII.tex](VII.tex). The displayed SHA-256 prefixes for the screened source (`5961793d832d366b`) and original archive (`0063ca56f501cd91`) match [the local checksums](SHA256SUMS). Hexagon separately identifies the submission package with SHA-256 `0d828d84b2fc1b75e16641ca1e4b5aaed347660a363b8cbcb37a35113306060f`. The repository PDF is a local build from the same source.

## VIII. Polynomial wave decay for measurable thick damping

[Paper VIII](VIII.pdf) · [Audit and priority comparisons](../AUDIT-THICK-WAVES.md) · [Checks](../check_thick_waves.py)

Theorem 3 gives a polynomial estimate on a thin Fourier shell using the original measurable set. Two cap selection arguments check the simultaneous mass and gradient bounds. Lemma 4 charges the full cost of the shell complement. Lemma 5 handles zero temporal frequency without an inverse wave operator. Theorem 1 and Section 5 distinguish uniform decay from the generator domain and decay for individual finite-energy solutions. Corollary 6 concerns polynomial stability for every fractional order.

Paper VIII was submitted to Hexagon on 25 December 2026 under CC BY 4.0 as **2612.07763**, with primarily AI-generated text and no parts checked and understood by a human. The private preview compiled successfully. The receipt confirms submission, with public release subject to moderation. Hexagon recorded source-package SHA-256 `52e62973631abf2da95b01b79f32138d989674f6dad015e159d6da0cf271a2ff`. The displayed prefixes for main.tex and VIII.zip match the [repository checksums](SHA256SUMS). The sole file in [VIII.zip](VIII.zip) is byte-identical to [VIII.tex](VIII.tex).

The internal audit found no blocking issue. The arguments have no external referee report or formal verification. The proof of the rough-set result is separate from the submitted Paper VII.

## IX. Observing free Schrödinger waves through hyperplane slices

[Paper IX](IX.pdf) · [Audit and priority comparisons](../AUDIT-SLICES.md) · [Checks](../check_slices.py)

Theorem 1 gives observability for thick sets of disk centers with spanning normals. The proof sums over carriers using a time window and the two normal frequency branches. The audit gives a second computation using just the Jacobian weight. Theorem 5 and Corollary 6 identify the worst unrestricted constant with a limit of finite minima and with the constant of one open detector. The positivity of that limit is unresolved. A finite planar check exhausts 1,296 patterns and independently integrates the minimizing wave.

Paper IX is a repository preprint. The internal audit found no blocking issue in the stated partial results. No human verification, formal proof or external peer review is claimed.

## X. Schrödinger observation after deletions of linear volume growth

[Paper X](X.pdf) · [Adversarial audit and prior work](../AUDIT-DELETIONS.md) · [Checks](../check_deletions.py)

The comparison is uniform in matrix size when the volume removed from a working detector grows at most linearly with cube side. The proof extracts a frequency ball using bilinear restriction, chooses a Gaussian separately on each spatial box and controls overlap after translation. Time filtering preserves the observation interval. A periodic extension needs the deletion bound only at the selected scale. The unrestricted matrix minimum has a polynomial lower bound. A size-independent lower bound for arbitrary admissible masks remains open.

Paper X is a repository preprint. The internal checks passed for the stated results. No human verification, formal proof or external review is claimed.

## Verification record for I–VI

The literature check used publication records, journal and preprint searches, primary PDFs and the prior comparisons linked above. It covered near-threshold scattering and phase matching, Bessel endpoints, resonance statistics, differential Galois theory, matrix oscillation, adiabatic transport, excitation tests, projection products and perturbations. Some comparisons rely on abstracts or secondary reports. In particular the Karnakov–Mur–Popov attribution follows Liverts and Barnea and the Praly attribution follows Barabanov and Ortega. No claim of an exhaustive priority search is made.

All six sources passed three pdfLaTeX passes without unresolved citations, undefined references or overfull boxes. The checks linked above and the [animation generator](../animations.py) ran in a fresh directory. The three regenerated SVG animations matched the repository files byte for byte. For exact build inputs and the commands to run the checks see the [reproduction instructions](../README.md#papers-and-proofs). Each ZIP is the source package uploaded to Hexagon. Its main.tex is byte-identical to the corresponding numbered TeX file. All six Hexagon previews compiled, and the displayed SHA-256 prefixes of all six screened main files matched the local source checksums. Paper I uses the two PDF figures supplied in [I.zip](I.zip). All other paper sources are self-contained. The scripts at the repository root are separate from the submission files.
