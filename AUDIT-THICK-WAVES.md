# Measurable damping and polynomial decay

25 December 2026 · [Paper VIII](papers/VIII.pdf) · [Source](papers/VIII.tex) · [Checks](check_thick_waves.py) · [Overview](README.md)

**Assessment.** I found no blocking mathematical gap in the argument below. This is an internal AI-assisted audit with independent calculations. There is no external referee report, human verification or formal proof. The literature comparisons support a provisional priority assessment.

## Which question is answered?

[Green and Kleinhenz, Question 2, p. 4](https://arxiv.org/pdf/2604.11695v1#page=4) asks about polynomial decay for relatively dense damping. The question does not specify a data norm. The preceding sentence links it to Schrödinger observability. Paper VIII states explicitly which estimates hold.

| Interpretation | Answer |
| --- | --- |
| Uniform polynomial wave energy decay from the generator domain, for every bounded nonnegative static damping with a uniform lower bound on cube averages | Yes, including zero mass. Theorem 1 gives a quantitative rate. |
| Uniform decay from that domain in the absence of relative density | No. At each prescribed horizon a translated solution retains almost all its energy. |
| A polynomial rate for every fixed state with only finite energy | No in general. An open thick damping leaving a strip undamped gives an obstruction by the uniform boundedness principle. |
| Uniform inverse-time energy decay or integrability for every measurable thick damping | Unresolved by this proof. [Paper VII](papers/VII.pdf) proves both when the level set contains a uniform network of balls. |
| Polynomial stability in [Suzuki, Problem 2, second bullet, p. 6](https://arxiv.org/pdf/2212.02481v2#page=6) | Yes for all positive orders. The first bullet concerns exponential stability and remains separate. |

## Independent checks of the shell estimate

**Direction of translation.** For a single Fourier mode the real trace acquires the phase $t(c-v\cdot\xi)$. Evaluation at $i$ multiplies it by $\exp(-(c-v\cdot\xi))$. The sign keeps the affine symbol nonnegative on the whole support. Reversing the imaginary direction produces growth, and translating only the solution without translating the detector destroys the boundary identity.

**A check without the exponential test weight.** Normalize the input to one. In Lemma 2 write $d\mu=|H(x)|^2dx\,P(t)dt/D$, $Z=|F_x(t)/H(x)|^2$ where $H$ is nonzero and $w={\bf1}_S(x-tv)$. Write $p=\int w\,d\mu\ge q$ and $A=\int_S |f|^2$. Dropping the zero set of $H$ can only decrease the upper bounds $\int Z\,d\mu\le1/D$ and $\int wZ\,d\mu\le A/D$. The disk submean inequality at each nonzero sample gives $\int\log Z\,d\mu\ge0$. This integration is legitimate because the positive part is bounded by $Z$ and the negative part is bounded in conditional integral by the positive part. Jensen on the two events gives

$$
0\le p\log\frac{A}{pD}+(1-p)\log\frac{1}{(1-p)D}.
$$

The second term vanishes at $p=1$. Binary entropy is at most $\log 2$, so $A\ge(D/2)^{1/p}\ge(D/2)^{1/q}$. The manuscript instead uses a regularized submean inequality and a free scalar multiplier. It never divides by $H$.

**The same cap must satisfy both estimates.** A large cap might in principle have a large demodulated gradient. At a maximum of the Gaussian mass the Hessian in each unit direction is nonpositive. This gives second moment at most $h^2/4$ in each direction, with no regularity assumption on the spectral data. Summing gives exactly the factor $d/4$. The second proof in the paper integrates over a thickened sphere and selects a cap by its mass and gradient simultaneously. The Gaussian radial factor must be retained on both sides of the comparison before averaging. The two proofs give the same polynomial power.

**Geometry.** The cap count costs exponent $d-1$ because the carrier region has volume at most a constant times $h(R+h)^{d-1}$. This argument includes $R<h$, when the shell can contain zero. Every eligible frequency is within $\sqrt2h$ of the outer sphere. The bound uses no angular separation of Fourier support.

**Rough damping.** The normalized cube average is over translates of the squared modulus of the demodulated cap. The translation difference costs at most $2|z|\lVert g\rVert_2\lVert\nabla g\rVert_2$. This averages a smooth quantity and never assumes the observed set contains a small ball. In the real boundary integral the common change of variables is exact at each real time. Null sets pose no difficulty after taking Borel representatives and applying Tonelli. A positive mean at one scale remains sufficient even when the detector has empty interior in every cube.

## Checking the decay exponent

1. Set $\beta=(d-1)/\eta$. For temporal frequency $r$, the choice $h=h_0/\log(e+r)$ makes $1/q-1/\eta$ of order $1/\log(e+r)$. The extra power of $1+R/h$ is bounded. Each unit of the shell exponent contributes one logarithmic factor through $1/h$.
2. Outside the projection, the first-row spectral gap is at least $h^2$. The squared inverse gap costs four logarithmic powers. On the projection the observation of the projected vector can cancel against that of its complement. The triangle inequality charges the entire complement loss to the stationary bound.
3. The generator domain is preserved by bounded damping. Differentiating in time gives an energy solution even when $av_0$ has no spatial derivative. Both dissipations are needed. With a fixed-width time cutoff the residual has bounded squared integral, whereas the time derivative of the cut-off velocity costs order $T$. Confusing these two bounds would give a spurious stronger conclusion.
4. The time transform is in the operator domain by self-adjointness and the transformed equation. The velocity at a fixed time need only be in the form domain. There is no division by the temporal frequency or by the wave operator at zero.
5. The mixed functional supplies the potential energy. Only a lower bound at the terminal time is needed. The cube Poincaré estimate supplies it at zero mass, where homogeneous energy alone cannot control displacement.
6. Dividing the integrated bound by $T$ gives the two costs $W(K)/T$ and $K^{-2}$. Balancing gives the energy power $2/(\beta+2)$ with logarithmic power $2(\beta+4)/(\beta+2)$. Taking a square root halves both powers. The pure power at the threshold is unproved.
7. For fractional order $s$, radius grows as $r^{2/s}$. The symbol derivative in squared radius contributes an inverse gap factor bounded by a constant times $(1+r)^{(4/s-2)_+}$ before squaring. At $s=2$ the fractional estimate agrees with the massive first row. The explicit inverse generator gives the precise stability convention in Suzuki's question.

**Necessity and quantifiers.** Failure of thickness supplies large cubes with arbitrarily small total damping. Choosing the translation after fixing the time horizon suffices to contradict uniform decay on a domain ball. For the undamped strip the oscillatory data stay bounded only in the weaker space, with domain norm growing like the frequency. That example cannot contradict Theorem 1. The Baire argument gives a fixed exceptional datum by intersecting countably many dense open sets.

## Comparisons with prior work

The search covered arXiv abstracts and full text, alphaXiv, OpenAlex, web searches and indexed Hexagon pages. Queries included relative density, d-GCC, thin annular uncertainty, polynomial stabilization, measurable damping, high-dimensional Klein–Gordon stability and the two original questions. Key comparisons follow.

| Source | Distinction |
| --- | --- |
| [Inami and Suzuki, Definition 1.6 and Theorem 1.7](https://arxiv.org/pdf/2212.01029v4#page=3) | Thickness, logarithmic decay and uniform decay from the domain were already equivalent in their positive-mass range. The new implication here is polynomial decay. |
| [Suzuki, Theorems 1.1, 2.1 and Problem 2](https://arxiv.org/pdf/2212.02481v2) | Spectral reduction and extrapolation are prior. The issue was a polynomial estimate under d-GCC alone. Definition 1.E uses balls, equivalent to cubes after a fixed change in scale. |
| [Green](https://arxiv.org/abs/1904.10946), [Wunsch](https://arxiv.org/abs/1511.06144), [Anantharaman and Léautaud](https://arxiv.org/abs/1210.6879) | Stronger one-dimensional results, periodic open damping in Euclidean space, and the compact observation-to-decay route, respectively. |
| [Green, Jaye and Mitkovski](https://arxiv.org/abs/1912.05077v3), [Green and Kleinhenz, Section 3](https://arxiv.org/pdf/2604.11695v1#page=12) | Annular inequalities under geometric control or additional regularity are central precedents. Paper VIII allows polynomial cost and uses a thinner shell. |
| [Jaye and Sethi](https://arxiv.org/abs/2608.27544), [Le Balc’h and Yu](https://arxiv.org/abs/2602.18371) | Compare fixed-width annuli on the two-torus under additional hypotheses and Euclidean observation with thickness at shrinking scales. |
| [Paper VII, Section 5](https://github.com/long-mathematics/aging-oscillators/blob/17819224b302b5849b0fc9a0e5c4c1a917980686/papers/VII.pdf) | The time cutoff and mixed functional are reused. The shell estimate replaces the interior window. A low and high temporal frequency split accounts for the loss. |

I found no earlier result establishing the polynomial conclusion for arbitrary measurable thick damping in all higher dimensions. This search cannot exclude parallel work, other terminology, or poorly indexed preprints. The main candidate for novelty is the exact-set inequality with polynomial cost for a shell of bounded width in squared frequency.

## Reproducibility

Run [check_thick_waves.py](check_thick_waves.py) and [check_observation.py](check_observation.py) with Python 3, NumPy and SciPy. The first script tests 15 atomic spectral distributions in dimensions 2, 3 and 7, the curvature and trace identities, Poisson reproduction, 44 weighted inequalities with a discontinuous periodic mask, fractional gaps and the exponent balance. The second checks the velocity cutoff equation at zero and five nonzero frequencies with singular stiffness and noncommuting damping. These tests challenge the calculations. They cannot certify infinite-dimensional estimates.
