# Aging springs in several dimensions

[Paper](matrix-springs.pdf) · [Source](matrix-springs.tex) · [Checks](check_matrix.py)

Internal adversarial audit, 25 December 2026. The note answers defined versions of the two broad questions in [Krisner and Troy](https://doi.org/10.3934/dcds.2025102) within the undamped, symmetric positive definite setting. The published questions and the prediction are on printed page **340**. The earlier base note's pinpoint to 341 was off by one page. The conclusion of Theorem 6.1 of [Resonance statistics](universality.pdf) concerns weak perturbations. It alone does not answer the system question.

## Correspondence to the original statements

| Original issue | Result and limit |
| --- | --- |
| Q1, general stiffness | For continuous positive scalar stiffness the first moment is necessary and sufficient for a prescribed nonzero finite terminal limit and for the full late escape property. The oscillatory comparisons require decreasing stiffness. Finite zero count alone can hold under weaker assumptions. |
| Q2, systems | Theorems 1 and 3 and Proposition 2 concern full vector zeros, the final threshold, multiplicity and the terminal map. Proposition 4 compares consecutive mixed boundary intervals at the same index. General vector events need not have matching indices. |
| Oscillation duration prediction | Fewer or more zeros, the last bounded zero and the last zero of a fixed unbounded solution are different observables. The earlier reversal theorem applies even after deleting both sets of resonances. The ordering holds almost surely along randomly rescaled dyadic sequences by summability. |

## Adversarial checks

1. **Necessity.** No limit of the derivative of an arbitrary bounded path is assumed. For a solution matrix tending to the identity the trace becomes concave on a tail, which yields the double integration bound. For launches the velocity limit matrix must be invertible by testing every nonzero direction. Multiplication on the right by its inverse before taking the trace is essential. A single bounded column in a system would not suffice.
2. **Variational endpoint.** A unit eigenvalue at the initial endpoint contributes a bounded launch, not an additional finite return. Zero extension at a moving Dirichlet end, constant extension at a free end and the weak equation exclude eigenvalue plateaus. The trace calculation is the squared Hilbert–Schmidt norm. The threshold is allowed at zero and can be absent. At fixed positive time the radial monotonicity follows by extending the path as a constant, avoiding any sign assertion for individual components.
3. **Multiplicity and escape.** The map from the right kernel of the bounded matrix to its left kernel is the derivative restricted to the right kernel. It is onto by the Wronskian and injectivity. A one-dimensional determinant sign test could miss an even-multiplicity return. Instead the proof follows the negative index of a symmetric matrix with positive derivative. Compact convergence after scaling brackets all positive limiting eigenvalues and the count excludes other branches. The scalar limiting coefficient for launch detuning is the inverse square of the bounded derivative at the final zero.
4. **Spacing and amplitudes.** At a free endpoint the value, not the derivative, is extended by a constant. Strict ordering of amplitudes under a differentiable strictly negative definite derivative does not rely on differentiating eigenvectors. The weaker continuous matrix order is used for nonstrict amplitude and speed bounds. A zero of the radial derivative is not generally a vector rest.
5. **Coordinate version.** In the analytic example the oscillatory part has norm one and its derivative anticommutes with it. The derivative of the stiffness is strictly negative definite. The leading transverse displacement is proportional to $-e^{-t}\cos t$. The full solution tends to a nonzero vector. The projection test also gives a necessary condition by choosing the other components of displacement to force the projected acceleration to have the opposite sign to a small initial projected velocity.

## Independent calculations

The numerical example uses local time $r=t-\tau$ with $\tau=1$. For positive $r$ choose a rotating symmetric logarithmic derivative with eigenvalues $1/[r(1+c r^2)]$ for $c=1,2$. Its rotation angle is $0.15\sin^2(\pi(r-1/4))$ on $[1/4,5/4]$ and zero outside. The stiffness is minus the derivative minus the square of this logarithmic derivative. It extends diagonally through zero with entries $3c/(1+c r^2)^2$. In the moving frame the off-diagonal term divided by the geometric mean of the diagonals has magnitude at most $0.15\pi(5/4)/(3\sqrt{2})<1$. Hence the matrix is positive definite. The constructed first-order flow gives an invertible bounded matrix for positive local time with a double zero at zero. This test requires no monotonicity of the stiffness.

The test integrates the bounded matrix backwards and integrates an independent launch matrix forwards, then continues with exact scalar basis functions past the twisting interval. The predicted constants 0.50108662 and 0.99783147 agreed with the rescaled return times to within two hundred-millionths at displacement 0.00001. On the rotating exponentially decaying example it checks alternating coordinate signs, positive radial growth for a late launch, and the transpose in the velocity identity. These floating-point diagnostics do not certify the theorems.

## Priority check

- [Aktosun, Klaus and Weder, Propositions 5.6–5.7](https://arxiv.org/pdf/1105.1794) already connect bounded zero-energy solutions with the Jost matrix kernel. The normalization and bounded solution space are classical.
- [Schulz-Baldes and Urban](https://arxiv.org/abs/1907.11494) treat the finite-interval matrix oscillation count and positivity of crossings. [Weder](https://arxiv.org/abs/1705.03157) treats matrix half-line Bargmann–Birman–Schwinger bounds. The count is a direct specialization of established variational ideas.
- The [principal-solution literature](https://doi.org/10.1016/j.jde.2015.06.027) addresses linear Hamiltonian systems in considerable generality. The scalar reflection comparison and the amplitude and energy identities have classical antecedents.
- Searches also covered aging-spring follow-ups, disconjugacy, moving boundary and conjugate-point asymptotics, matrix scattering lengths, pole residues and critical couplings. No exact match was located for the moving-launch inverse-square singular-value formula with multiplicity under only a first moment, or for the specific analytic rotating example. These are candidates for a distinct contribution. Some comparisons were abstract-only. There is no claim that the general spectral theory is new or that this is an exhaustive priority search.

The audit used separate calculations and numerical formulations. It is internal, without external peer review or formal verification.
