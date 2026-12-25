# Paper VII — proof audit and priority comparisons

25 December 2026 · [Paper](papers/VII.pdf) · [Source](papers/VII.tex) · [Numerical checks](check_observation.py) · [Overview](README.md)

**Assessment** — The revised manuscript passed this internal mathematical audit. The main estimates were rederived from the equations. The audit and original draft are AI-assisted. There has been no independent referee report, human verification or formal proof. No priority claim rests on an unsuccessful literature search.

## What the results say

| Question | Conclusion | Limit |
| --- | --- | --- |
| Hante, Sigalotti and Tucsnak, Example 3.2, (34) | Corollary 2.2 gives a single positive constant for every time set of given measure. Theorem 4.1 gives exponential stability under persistent excitation. | Nonempty spatial subinterval and free Dirichlet evolution. |
| Green and Kleinhenz, Question 1 | Corollary 3.3 gives necessity and sufficiency in every dimension, including arbitrary positive observation times and uniformity in the time schedule. | Bounded nonnegative uniformly continuous weights. Constants may depend on the spatial scale and modulus of continuity. |
| Green and Kleinhenz, Question 2 | Theorem 5.1 gives integrable energy and a uniform inverse-time bound for static damping positive on a network of balls. | Covers the uniformly continuous class of Question 1. The second question itself does not expressly impose this regularity. For arbitrary measurable thick damping see [Paper VIII](papers/VIII.pdf), which proves polynomial decay with a weaker rate. |

## 1. Moving windows and analytic continuation

The frequencies at the edge of a large cluster are a useful test of the sign. Writing the spatial mode as the sum of the carrier and a displacement gives

$$
-|k+\ell|^2+|k|^2+2k\cdot\ell=-|\ell|^2.
$$

The transform uses the window without complex conjugation. The Fourier factor is therefore evaluated at the negative displacement. Moving in the opposite direction leaves a linear term. On the torus the resulting polynomial in the unit disk has precisely one contribution to its constant coefficient. On Euclidean space only the spectral integral is continued into the lower half-plane. No analytic continuation of the compact spatial window is required.

**Order of integration.** At fixed real time and fixed carrier change the moving center to the actual center. The selection of active centers is then independent of the carrier. Only now apply Parseval in the carrier. At a fixed value of the untranslated center that Parseval step would be invalid. Nonnegativity permits interchanging the other integrals.

**Near zeros.** The interior sample can vanish. Restrict the ratio to the set where its denominator is nonzero and weight by the squared denominator. Its zero set carries no probability, and deletion reduces the upper bounds on both moments. Apply the logarithmic inequality first for each fixed carrier and center. The upper bound for reverse Fatou at this step need not be uniform. The global first moment bounds the positive logarithm, and the conditional inequality then bounds the negative part by Tonelli. This rules out subtracting two infinite logarithmic integrals.

**Fractional time weights.** Normalize the two densities given by the observation weight and its complement. Jensen gives the stated factor in Lemma 1.1 including the limiting case of full weight. On the circle the factor from normalized time is pi/2 after Dirichlet rescaling. Restricting to the positive spatial copy contributes another factor of 1/2. This gives the factor 4/pi in Corollary 2.2. For a longer horizon only one of the pieces needs to carry the average mass.

## 2. Euclidean lower bound by two routes

A possible failure would be concentration of the interior mass away from the admissible centers after a carrier-dependent translation. In Theorem 3.2 thickness is required on **every** cube of the specified size. It survives that translation for every carrier. The proof needs the gradient estimate only after integration over carriers. A uniform relative gradient bound at each carrier is unnecessary.

The first route integrates in the spatial center and uses the Poincaré inequality on each translated set. For a nonnegative window the heat kernel formula shows that the product of the heat mass and the time parameter to the power half the dimension is nondecreasing. Logarithmic differentiation yields

$$
\frac{D_1(\tau)}{D_0(\tau)}\le\frac{d}{4\tau}.
$$

This fixes the smoothing time independently of the data and the schedule. The resulting fraction of the interior mass on active centers is at least one quarter of the thickness fraction.

The second route undoes the translation at a real time and uses the complex heat window from the end of the proof of Theorem 3.2. Its additional phase cancels the free phase. Plancherel in the carrier now expresses the interior mass as the spatial probability density of the free solution averaged against a translate of the squared heat window. The same cube estimate applies to this window alone. Its tails are harmless in this lower bound. The upper bound on observed mass still uses the original compact window.

The Poisson kernel is bounded above by the reciprocal of pi times the smoothing time, and bounded below by its endpoint value on the centered time interval. With squared norms the logarithmic lemma therefore gives the prefactor and exponent in Theorem 3.2. No probability measure on all spatial translates is assumed. The weight from the interior sample supplies a finite probability measure.

**Testing the hypotheses.** A positive spatial average gives sufficiently many centers above half the mean. Uniform continuity gives the same window radius around all of them. Without it that radius can collapse. Conversely, failure of relative density gives arbitrarily large cubes of arbitrarily small total weight. A translated Schwartz packet over a fixed compact interval disproves observation on such a sequence. The Gaussian test for optimal time order assumes a fixed missed ball and takes a single active interval. It gives no optimal spatial constant or unique worst schedule.

## 3. Massless waves

The main dangers are the continuous spectrum at zero, differentiating rough damping and losing a derivative in the stationary estimate.

**Check of the initial argument.** In the Laplace-transform proof the form sum of the stiffness and damping is coercive by the cube inequality. Conjugation by its inverse square root gives a positive contraction, say $B$. The low-frequency unperturbed pencil is $B+z(I-B)$. Its inverse is bounded by a constant times $1/|z|$ in the small right half-disk. The quadratic perturbation is absorbed by a norm bound, without commuting the inverse form sum past $B$. For the fixed initial vector the spectral integral must precede taking a supremum over spectral values. For each $\lambda>0$,

$$
\int_{\mathbb R}\frac{\lambda}{(\lambda+|s|)^2}\,ds=2.
$$

At zero the integrand can be defined to vanish. Integrating the pointwise supremum instead would give a false logarithmic divergence. Away from zero the high spectral correction cancels the second derivative of the forcing term in the velocity equation. With cutoff length $R$ and intermediate frequency ceiling $M$, the recursive coefficient is of order $M^4/R^2$. Choosing $M$ to be a small fixed multiple of the square root of $R$ makes the iteration contract even after multiplying the energy by $R$.

**Independent proof used in the revised paper.** Apply the stationary estimate to the time transform of a cut-off velocity. Take fixed-width end intervals. Both dissipations are integrable because the original state is strong and its time derivative is an energy solution. Static damping is essential here. The wave residual consists of the damped acceleration and two terms confined to the ends. All three have bounded squared integral independently of the horizon. Spatial regularity of the transformed velocity follows from the transformed equation at each temporal frequency. Assuming two spatial derivatives for the velocity at each instant would be an error.

Plancherel gives integrability of kinetic energy. The mixed functional in Section 5 is bounded below by the energy estimate and the cube inequality. Its derivative is kinetic energy minus potential energy, which integrates to the missing bound. This avoids a mass gap and any commutation of the Laplacian with damping. In particular

$$
\int_0^\infty E(t)\,dt < \infty,\qquad
tE(t)\le 2\int_{t/2}^t E(s)\,ds\longrightarrow0.
$$

**Uniform sharpness.** With constant unit damping and zero mass, normalize a different slow-mode packet at each horizon $T$, on the shell $1/T\le|\xi|^2\le2/T$. Its data norms stay bounded and $TE(T)$ stays bounded below. This rules out a uniform little-oh improvement. No single fixed solution violates the preceding limit. The theorem concerns energy, with one extra derivative of data, and does not assert a uniform decay rate for the massless displacement in the full spatial norm.

## 4. Other checks

- The first and third quarters remove all nonzero gaps between squared integers by their residues modulo four. Testing one mode gives the universal upper bound. The strict comparisons use two-mode compressions. No infinite-dimensional minimum needs to be attained in the general formula.
- The interval comparison for nonlinear damping uses a Lipschitz integral equation in the interaction frame and the real part of the energy pairing. Necessity of persistent excitation is asserted only for uniform exponential stability of the stated linear model over all starts.
- The optional use of [Paper VI, Theorem 1](papers/VI.pdf) passes through finite-rank compressions. Dominated convergence is applied to vectors. No operator-norm continuity of the free group is assumed. Neither main PDE theorem depends on the sharp comparison constant.
- The [test script](check_observation.py) checks two spatial intervals, three schedules and 100 sine modes, both window identities with shifted Gaussian test functions, the heat ratio with an asymmetric compact window, the two dissipations and mixed identity with a singular stiffness and noncommuting damping, and the slow root on three shells. Gaussians test identities only. Finite tests cannot establish an infinite-dimensional lower bound.

## 5. Priority search

The comparison used primary papers, arXiv full-text and title searches, OpenAlex and alphaXiv discovery and web searches including indexed Hexagon pages. Search terms included relative density, comb geometric control, thick sets, uniform measurable time sets, intermittent damping, fast control costs, network control, massless low frequencies and transfer from Schrödinger observation. The scope of each comparison matters.

| Earlier work | Overlap and distinction |
| --- | --- |
| [Hante, Sigalotti and Tucsnak, Example 3.2](https://arxiv.org/pdf/1108.4327v2#page=10) | Equation (34) explicitly asks for uniformity over the time set. Their stability implication is prior. The scheduling comparison here concerns their spatial observation functional. It makes no claim about the separate scalar problem of [Seidman](https://doi.org/10.1016/1385-7258%2886%2990031-4). |
| [Green and Kleinhenz, p. 4](https://arxiv.org/pdf/2604.11695v1#page=4) | Their comb geometric condition is sufficient. They ask whether relative density suffices for uniformly continuous weights and ask about polynomial wave decay. They already point out the connection between the questions. |
| [Martin and Pravda-Starov](https://arxiv.org/abs/2007.04096), [Huang, Wang and Wang](https://arxiv.org/abs/2003.11263), [Su, Sun and Yuan](https://arxiv.org/abs/2309.00963) | Necessity and the one-dimensional thick-set theory have precedents. The last work treats short intervals with potentials. Paper VII restricts to the free equation and gives schedule uniformity in all dimensions under its spatial hypotheses. |
| [Täufer, Theorem 2](https://arxiv.org/abs/2206.10204), [Le Balc’h and Yu](https://arxiv.org/abs/2602.18371) | Periodic open regions and measurable regions thick at shrinking scales, respectively. The fixed network in Paper VII may be nonperiodic. |
| [Burq and Zhu, Theorem 1.2](https://arxiv.org/abs/2509.23965), [Burq and Zhu, Theorem 1](https://arxiv.org/abs/2510.24517) | Include observation from fixed measurable time sets in their settings. A set-dependent constant does not by itself give a bound in terms of measure alone. |
| [Miller](https://arxiv.org/abs/math/0309040), [Tao](https://arxiv.org/abs/2001.00690), [Le Balc’h and Yu, Theorem 1.1, v3](https://arxiv.org/pdf/2605.02480v3#page=1) | Fast-control lower bounds, small-ball estimates and a dimension-dependent exponential tower for boxes. The comparison in Paper VII concerns small active time at fixed geometry. The torus comparison uses the revised September PDF. |
| [Anantharaman and Léautaud, Theorem 2.3](https://arxiv.org/abs/1210.6879), [Wunsch, Theorem 1](https://arxiv.org/abs/1511.06144) | The observation-to-decay mechanism and the inverse-time energy rate have antecedents. The former uses compact resolvent, the latter positive mass and a periodic open damping lower bound. |
| [Burq and Joly, Theorem 1.3](https://arxiv.org/abs/1408.6054), [Joly and Royer](https://arxiv.org/abs/1703.05112) | Network damping with logarithmic rates in a broader metric setting, and diffusion analysis for asymptotically periodic damping. The present combination is a flat metric, a nonperiodic network, possibly zero mass, and a time-integrated estimate. |
| [Miller, resolvent criterion](https://arxiv.org/abs/math/0402058) | The necessary stationary bound from observation is classical. The short Duhamel estimate in Section 5 makes the uniformity at zero frequency explicit. |
| [Inami and Suzuki, Theorem 1.7](https://arxiv.org/pdf/2212.01029v4#page=3) | For the positive-mass Klein–Gordon equation in higher dimensions their logarithmic decay criterion permits thick level sets with no interior. The ball hypothesis of Theorem 5.1 is stronger. The conclusion here includes integrable energy and zero mass. |
| [Royer](https://arxiv.org/abs/1709.04197), [Green](https://arxiv.org/abs/1904.10946), [Green, Jaye and Mitkovski](https://arxiv.org/abs/1912.05077) | Compare periodic damping with estimates uniform in its scale, one-dimensional fractional waves, and higher-dimensional geometric control. A network of balls can leave arbitrarily long undamped corridors. |

No earlier result matching the full higher-dimensional Euclidean observation statement or the full wave estimate under these hypotheses was found in this search. Search coverage of recent preprints and unindexed manuscripts is incomplete. Priority remains provisional.

## 6. Final checks for the submitted text

- **Moving geometry.** The center condition is joint measurability with a fixed window. When the hypothesis is given in terms of balls, integrate the complement of the region over each translated half ball and take its zero set. This constructs all eligible centers without a measurable choice of one ball per cube. Null sets in a translated window disappear by Tonelli. The Euclidean estimate uses the first nonzero Neumann eigenvalue on a cube, giving the Poincaré constant $L^2/\pi^2$ independently of dimension.
- **Sharpness and quantifiers.** A missed ball is required for the Gaussian lower example. On the torus the periodized packet has a nonzero constant coefficient, so normalization cannot enlarge its observed tail by an exponential factor. Observing the entire space gives cost exactly $1/\mu$ in ordinary time. A universal exponential lower bound without any geometric qualification would be false.
- **Wave endpoints.** The two unit transition intervals keep the cutoff errors bounded as the horizon tends to infinity. In the mixed functional the inequality $xy\le C_0x^2+y^2/(4C_0)$ leaves a positive quarter of the damped displacement term. The time integral needs a lower bound on the terminal functional only. The zero-mass proof never divides by the temporal frequency.
- **Numerical challenge.** The test `cutoff_identity` integrates the velocity and the residual separately for horizons 3 and 13 and frequencies 0, 0.00001, 0.1, −1, 3 and −4.7. The stiffness has a kernel and the damping is a noncommuting projection. The transformed equation passed with absolute tolerance 2e−11 and relative tolerance 1e−10. This checks signs and endpoint contributions independently of the proof.
