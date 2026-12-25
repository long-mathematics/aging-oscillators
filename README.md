# Aging oscillators

**Can a spring that weakens faster cross equilibrium later?** Yes. Its last crossing can come a million times later than the other spring’s, or more. Yet changing just a constant in the second spring’s time scale can make that reversal impossible.

An aging spring obeys

$$
x''(t)+\omega(t)^2x(t)=0.
$$

The stiffness $\omega(t)^2$ decreases with time. When it decays fast enough, oscillations end and the mass approaches rest or drifts away. The surprising part is what happens just before the motion settles into that final behavior.

Give two springs the same launch from equilibrium at unit velocity, with stiffness $(1+t/Z)^{-4}$. A smaller $Z$ means faster aging. Watch the dashed equilibrium line and the two highlighted crossing times.

![Two spring masses and their displacement curves on the same clock. The slower-aging spring crosses three times, ending at 52.23. The faster-aging spring crosses twice, ending at 70.29.](figures/last-crossings.svg)

The orange mass crosses **more often**. The teal mass crosses **later**. The pale curves show the full paths, and the dots move with the masses. Both paths come from the exact solution

$$
x(t)=(1+t/Z)\sin\left(\frac{t}{1+t/Z}\right).
$$

## A tiny change with a large effect

How large can the delay get? Keep the same stiffness profile and launch, but now set the first time scale to $Z_0=2\lambda$. The second spring weakens much more slowly, on a scale proportional to $\lambda^2$.

![Last-zero time ratio just above resonance. The unlocked pair crosses the equal-time line, while the locked pair stays near 0.083.](figures/reversal.svg)

The plot uses exact solutions just above $\lambda=12\pi$. A ratio above one means the faster-aging spring crosses last. At a distance of just 0.0001 above resonance, changing the second time scale gives two very different outcomes.

| Second spring | Last-zero time ratio | What happens at large scales |
| --- | ---: | --- |
| Unlocked, $Z_1=2\lambda^2$ | 8.67 | The ratio can be arbitrarily large. |
| Locked, $Z_1=4\lambda^2/\pi$ | 0.0833 | The ratio tends to zero. |

For the unlocked pair, choose $\lambda$ uniformly from $[X,2X]$. The probability that the first spring crosses last is asymptotic to $1/(4X^2)$. The reversal becomes rare even as its possible size grows without bound.

[Exact calculation and proof, Sections B.4–B.5](papers/II.pdf) · [Plot code](reversal_figure.py)

## Why the last crossing can be so late

There is a special direction of initial displacement and velocity for which the solution stays bounded. Its final zero is a **sharp threshold**. A solution that crosses equilibrium later must then move monotonically away from it.

Far out in time, many of these solutions are close to a straight line. At resonance the terminal velocity vanishes. On one side of resonance a tiny velocity points back toward equilibrium, and the mass takes a very long time to get there. In the locked pair above, both terminal velocities vanish together. That coincidence removes the first spring's timing advantage.

## What happens for stretched exponentials?

For the family

$$
\omega(t)^2=e^{-\varepsilon t^p},\qquad p>0,
$$

take any fixed exponents $p_0>p_1>0$ and any fixed nonzero initial data for each spring. As $\varepsilon$ decreases to zero, the ratio $R$ of their last-zero times has lower limit zero and upper limit infinity.

**How large is a reversal?** Sample $\varepsilon$ uniformly from $[E,2E]$. Given that the first spring crosses later, the chance it takes more than $b$ times as long approaches $1/b$ for $b\ge1$. The conditional median tends to 2. For exponents 1 and 1/2 the reversal probability itself is

$$
\Pr(R>1)\sim\frac{3E}{32\log^2(2/E)}\qquad(E\to0^+).
$$

**What happens at exact resonances?** Sample only the values at which the first spring stays bounded. Any finite collection of distinct smaller exponents has jointly uniform phase offsets modulo $\pi$ along this sequence. Their centered and scaled last zeros have an independent product law in the limit. All the springs are deterministic.

## Where the approximations work

![Exact bounded motion compared with leading WKB and a two-term tail approximation. WKB follows the oscillations but grows past the transition.](figures/transition.svg)

For an exponentially weakening spring the exact bounded motion in scaled time is $J_0(e^{-s})$. Leading WKB places the last zero within 0.021 scaled time units, yet predicts an amplitude that grows without bound. The exact solution tends to one.

- **WKB** tracks the phase accumulated over many oscillations.
- **Renormalization** locates the transition by comparing the inverse frequency with the time it takes the log frequency to change by one unit. Rescaling there reveals a Bessel profile for a broad class of aging laws.
- **Integral equations** control the late motion and the small velocity that determines a delayed crossing.
- **Smooth quantization** locates exact resonances. Derivative bounds show when sampling one spring at those resonances distributes the other phases uniformly, even when a leading approximation predicts perfect alignment.

## What changes when springs are coupled?

A coupled system can move steadily away from the origin while one of its coordinates keeps changing sign. So it matters whether we ask when **one mass** crosses equilibrium or when **all masses** return together.

For a continuous symmetric positive definite stiffness matrix $K(t)$, the following condition is exact.

$$
\int_0^\infty t \mathrm{tr}(K(t)) \mathrm{d}t < \infty.
$$

It guarantees that every sufficiently late launch from the origin with nonzero velocity moves strictly farther away and approaches a nonzero velocity. Conversely, that escape property forces the integral to be finite. The same condition lets us prescribe any final resting position. The springs can be strongly coupled, and their normal modes can rotate over time.

[The system theorem and an example with infinitely many coordinate crossings](papers/III.pdf) address the two questions raised by [Krisner and Troy](https://doi.org/10.3934/dcds.2025102) about other stiffness laws and systems of oscillators.

### Same frequencies, three different outcomes

Imagine three pairs of coupled springs. At every instant all three pairs have exactly the same two natural frequencies. Their stiffness matrices decrease strictly, and after a sufficiently late launch none returns to the origin. Only the way the principal directions turn is different.

| Principal directions | Long-term motion |
| --- | --- |
| Fixed | A launch can approach a nonzero velocity. |
| Turning slowly | A launch can approach a positive speed while its direction keeps making full turns. |
| Turning faster | Every velocity tends to zero. |

In the middle example, **every fixed projection changes sign infinitely often**. An observer following one coordinate sees endless crossings even as the system moves steadily farther away.

![A turning velocity vector approaches the unit circle. Its speed approaches one while its horizontal component crosses zero four times.](figures/turning-velocity.svg)

The teal arrow is **velocity**. Its length settles near one while its tip circles the origin. The gold shadow on the horizontal axis gives the signed component plotted on the right. This is an exact solution of the middle system. To fit two turns on screen, the animation advances the angle $\theta=\log\log\log t$ uniformly, starting at $\theta=2$.

[Speed and direction](papers/III.pdf) gives a test for how many independent motions retain speed. For a planar system with positive definite stiffness and no late returns, there is a simple test when the integral above diverges. Divide the remaining time into intervals that each contribute one unit to that integral. Integrate the time-weighted stiffness matrix over each overlapping pair of intervals. If the smaller eigenvalues of those matrices have finite sum, one independent motion retains speed. If the sum diverges, every speed tends to zero.

### Following strongly coupled motion

When the frequencies decay on a common scale, [the matrix connection formula](papers/IV.pdf) separates the long oscillatory motion from the final transition. The first calculation tracks how modes mix. The second gives the slope and intercept of the line the motion approaches in scaled coordinates. It remains valid when two positive frequencies coincide. In the paper’s example with steadily rotating axes, one transition calculation works for every sufficiently large dilation.

## Which motions survive in higher dimensions?

For a spring with no returns after a fixed starting time, there is a surprisingly short calculation. When the trace integral above diverges, split it into units as in the planar test. On each interval form the matrix

$$
B_j=\int_{I_j} t K(t) \mathrm{d}t.
$$

Start with the identity matrix and multiply on the left by $I-B_j/2$ at each step. **Every velocity tends to zero exactly when this product tends to zero.** The rank of the limiting Gram matrix counts how many independent motions retain speed. The product can keep turning even when its Gram matrix settles.

Why did the planar test use two intervals? In three dimensions a spring can act on one axis at a time, visiting each axis infinitely often. Any two successive steps leave a direction untouched, yet every velocity can die away.

The [higher-dimensional test](papers/V.pdf) lets the signal decide when to end a block. Wait until the block product has reduced squared length by at least a quarter on a subspace of codimension one. Start a new block. For each adjacent pair of complete blocks, record the smallest fraction of squared length lost by any unit vector. Every velocity dies away exactly when these losses have infinite sum. A block that never ends leaves only finitely many terms.

## What interval averages can hide

The same calculation tests stability of a gradient estimator. In this setting the state is the estimation error, and the interval matrices measure what the observations reveal about its direction.

For the gradient flow, the half-step product estimates **squared length lost** from the same start within a sharp factor of about 2.09307. Estimating how much of a tiny signal **remains** is harder. Two planar experiments with identical interval matrices give the following results after 201 time units.

| Damping in the middle unit | Largest final length from a unit start |
| --- | ---: |
| Along the two coordinate axes in succession | 2.90 × 10⁻⁴⁴ |
| Half a unit along each of two tilted axes | 0.03352 |

The first and last 100 units are identical in both experiments. Changing the order and directions of damping in the middle lets some of the surviving signal move into the direction protected at the end. [The quantitative paper](papers/VI.pdf) gives the exact example and explains when adjacent losses also control the logarithmic decay rate.

**Which errors matter?** For a bounded regressor, stability survives every perturbation that vanishes at infinity exactly when there is a positive uniform margin to failure. Measurement noise can behave very differently. A unit regressor rotating through angle $\sqrt{1+t}$ tolerates every uniform regressor change of size strictly below one, yet vanishing observation noise can keep the estimation error at unit length forever.

![Estimation errors under the same rotating measurement. The clean error spirals inward. With fading noise the error keeps circling at unit length.](figures/fading-noise.svg)

Both errors start at the same point. The dashed line shows the rotating measurement direction. On the right the noise $w(t)=-1/(2\sqrt{1+t})$ keeps the error perpendicular to that line. The bars show magnitudes on a common scale from zero to one. The animation covers two turns at a constant angular pace. [Exact solution and noise criterion](papers/VI.pdf)

## Beyond the basic spring

For a class of aging laws with a logarithmic correction, the discrepancy of the sampled phases decays at least as fast as a fixed negative power of the sample size. For power-law tails the frequency of reversals depends on the mean reciprocal of the normalized last-zero time. At one critical decay rate the final zeros instead follow an Airy profile.

The papers also examine weakly coupled springs, a cubic restoring force, exponentially small spectral shifts and the arithmetic of Bessel zeros. One arithmetic result concerns the distribution of the final crossing. At a fixed positive rational Bessel order $\nu$ with $2\nu$ nonintegral, at most one of its centered quantiles at rational probability levels can be algebraic. In the exponential model the first positive zero $j_{0,1}$ of $J_0$ is transcendental. Whether the logarithmic gap $\log(j_{0,1}/2)$ is transcendental remains open here.

## When should you switch on a detector?

Consider a free quantum particle on the unit interval with zero boundary values. A detector watches only part of the segment and can run for half a period. Should it stay on for one continuous stretch?

[Paper VII](papers/VII.pdf) gives an exact answer. **Watch the first and third quarters.** This schedule maximizes the minimum signal over all unit-norm initial states for every observation subinterval. For a detector covering the segment from 1/24 to 1/4, it beats every continuous half period. The reason comes from arithmetic. Differences of integer squares are odd or divisible by four. The two observation windows cancel the interference terms in both cases.

Even a badly timed schedule works if the total active time is positive. For the free Schrödinger equation on a standard torus in any dimension, a fixed nonempty open region and a fixed time horizon, the cost of recovering the initial squared norm grows at most like $\exp(C/\mu)$ as the active time $\mu$ shrinks. The bound holds however that time is split up. On the Dirichlet interval, this uniformity answers [the question following equation (34) of Hante, Sigalotti and Tucsnak](https://arxiv.org/pdf/1108.4327v2#page=10).

The exponential dependence has a physical explanation. If the detector misses a ball, put a narrow Gaussian packet inside it and switch the detector on for one short interval. Only an exponentially small tail reaches the detector during that time. This gives the matching order for the worst schedule on the torus and in Euclidean space.

### From observation to damping

In Euclidean space, a bounded, nonnegative, uniformly continuous detector works exactly when its average signal weight has a positive lower bound on every cube of some fixed size. This answers [Green and Kleinhenz’s first question](https://arxiv.org/pdf/2604.11695v1#page=4) in every dimension, with the same bound on cost for intermittent observation. The proof moves a small window at the velocity of each Fourier mode. This cancels the linear part of the phase and brings Jensen’s inequality into play.

Their second question asks about wave decay. Paper VII gives a result for **time-independent damping**. Suppose every cube of some fixed size contains a ball of a common positive radius where the bounded nonnegative damping stays above a fixed positive threshold. The balls may be irregularly spaced. With one extra derivative of initial regularity, the wave energy is integrable over time and satisfies

$$
E(t) \le \frac{C}{1+t}\left(\|u_0\|_{H^2}^2+\|v_0\|_{H^1}^2\right).
$$

This includes zero mass. For each fixed initial state, $tE(t)$ tends to zero. Across all initial states the displayed rate is optimal at zero mass, even for constant damping.

[Proofs and scope](papers/VII.pdf) · [Audit and prior work](AUDIT-OBSERVATION.md) · [Reproducible checks](check_observation.py)

### Can damping work without a single open ball?

**Yes.** Imagine putting a piece of a fat Cantor set in every unit cell. The damped patches can have positive volume yet contain no open ball, and their positions can vary from cell to cell.

[Paper VIII](papers/VIII.pdf) answers [Green and Kleinhenz’s second question](https://arxiv.org/pdf/2604.11695v1#page=4) for bounded, nonnegative, time-independent damping in every higher dimension. With one extra derivative of data, **uniform polynomial energy decay holds exactly when the average damping has a positive lower bound on all cubes of some fixed size.** This includes massless waves.

Suppose the damping exceeds a fixed positive threshold on at least a fraction $\eta$ of each such cube. The energy estimate holds for every exponent in the range

$$
E(t) \le C_\gamma (1+t)^{-\gamma}
\left(\lVert u_0\rVert_{H^2}^2+\lVert v_0\rVert_{H^1}^2\right),
\qquad 0 < \gamma < \frac{2\eta}{d-1+2\eta}.
$$

For example, half coverage in the plane gives every exponent below one half. The paper gives a logarithmic correction at the displayed threshold. The best rate for arbitrary measurable damping remains open.

The key is to look at waves with nearly the same frequency. An imaginary translation selects a small patch on the frequency sphere. Real translations then test the actual damped set, however fragmented it is. The cost grows only polynomially with frequency. The argument also answers the [polynomial part of Suzuki’s Problem 2](https://arxiv.org/pdf/2212.02481v2#page=6) for fractional Klein–Gordon equations of every positive order.

The data space matters. An undamped strip can carry high-frequency packets for arbitrarily long times. With only finite energy, some initial states have no polynomial rate at all.

[Proof and counterexample](papers/VIII.pdf) · [Audit and prior work](AUDIT-THICK-WAVES.md) · [Reproducible checks](check_thick_waves.py)

### Can we observe a quantum particle through a set with empty interior?

[Paper IX](papers/IX.pdf) gives a positive answer for detectors built from hyperplane slices. In the plane, imagine a detector made of horizontal and vertical line segments. The segments can sit at heights and offsets drawn from fat Cantor sets. The pattern can change from cell to cell, and the detector can contain no open ball.

The theorem requires a fixed segment length and a positive fraction of eligible centers in every sufficiently large square for each orientation. In higher dimensions the segments become disks in hyperplanes whose normals span the space. **The observation cost is independent of frequency for every positive time.** The proof uses the time frequency of the wave to recover the spatial coordinate missing from each slice. The integrable energy bound for damped waves then holds in this geometry as well.

**Does volume fraction alone suffice for Schrödinger observation?** This remains open here. A product of nowhere dense sets can have positive volume without containing a disk in any hyperplane. Paper IX reduces the general question to a sequence of finite matrix problems. Each minimum is positive. The missing step is a lower bound that holds as the matrices grow.

[Proofs and reductions](papers/IX.pdf) · [Audit and prior work](AUDIT-SLICES.md) · [Matrix and Fourier checks](check_slices.py)

### How much of a detector can disappear?

Imagine a working detector spread across the plane. Erase an entire strip of fixed width, stretching to infinity. You can also punch a dense collection of tiny holes of finite total area through what remains. **Every observation time that worked before still works.** The cost can increase.

[Paper X](papers/X.pdf) proves this in every dimension $d\ge2$ whenever the volume erased in each cube of side $r\ge1$ is at most $Ar$, for a fixed $A$. The comparison even works for an individual wave. A wave that becomes invisible to a thick detector cannot be hiding most of its mass in a single tube of fixed width.

For the finite matrices, suppose the original least eigenvalue is at least $b>0$ and the replacement keeps the required fraction of each unit cell. If the same deletion bound holds up to the side $N$ of the torus, the new least eigenvalue is at least

$$
c(1+A)^{-C}.
$$

The constants are independent of $N$. With only the cell condition, the proof gives a lower bound that **decreases** as a power of $N$. The remaining challenge is a wave spread over many spatial regions and many frequencies at once.

[Comparison theorem](papers/X.pdf) · [Audit and prior work](AUDIT-DELETIONS.md) · [Checks](check_deletions.py)

### Two open problems

1. **Uniform small deletions.** Can a high-frequency wave in the plane keep almost all its mass on a set that fills only a tiny fraction of every unit cell? The current upper bound on that mass fraction is of order $(\kappa\log\log R)^{1/2}$ at frequency $R$ and density $\kappa$. A bound that tends to zero with $\kappa$ and does not depend on $R$ is still missing.
2. **The main goal.** Is every thick measurable set in the plane observable for the free Schrödinger equation?

[Self-contained brief for anyone who wants to work on them](notes/thick-set-observability-problems.md) · [Working note with the log log estimate](notes/density-deletion.pdf) · [TeX](notes/density-deletion.tex)

The note was generated by Claude under the contributor's direction. Neither file has been verified by a human or reviewed externally.

## Papers and proofs

| Paper | What it explains | Files | Hexagon ID |
| --- | --- | --- | --- |
| [I. Aging oscillators beyond exponential decay](papers/I.pdf) | How the last crossing and final velocity emerge from a Bessel approximation. | [TeX](papers/I.tex) · [ZIP](papers/I.zip) | 2612.07724 |
| [II. Resonance statistics for aging oscillators](papers/II.pdf) | How often the order of the last crossings reverses, and how phase locking prevents it. | [TeX](papers/II.tex) · [ZIP](papers/II.zip) | 2612.07725 |
| [III. Escape and limiting speed in systems of aging springs](papers/III.pdf) | How identical stiffness eigenvalues can give three different long-term motions. | [TeX](papers/III.tex) · [ZIP](papers/III.zip) | 2612.07726 |
| [IV. A connection formula for strongly coupled aging springs](papers/IV.pdf) | How to track mode mixing through frequency crossings. | [TeX](papers/IV.tex) · [ZIP](papers/IV.zip) | 2612.07727 |
| [V. When does every solution of a degenerate gradient flow decay?](papers/V.pdf) | Which observation sequences force decay, and which perturbations preserve it. | [TeX](papers/V.tex) · [ZIP](papers/V.zip) | 2612.07728 |
| [VI. How much decay do interval Gramians determine?](papers/VI.pdf) | What averaged measurements reveal about dissipation, noise and logarithmic decay. | [TeX](papers/VI.tex) · [ZIP](papers/VI.zip) | 2612.07729 |
| [VII. Moving windows and intermittent observation of the free Schrödinger equation](papers/VII.pdf) | Optimal timing for a detector, observability in all dimensions and decay of massless waves. | [TeX](papers/VII.tex) · [ZIP](papers/VII.zip) | 2612.07742 |
| [VIII. Polynomial wave decay for measurable thick damping](papers/VIII.pdf) | Why a fixed volume fraction suffices even when the damped set has empty interior. | [TeX](papers/VIII.tex) · [ZIP](papers/VIII.zip) | 2612.07763 |
| [IX. Observing free Schrödinger waves through hyperplane slices](papers/IX.pdf) | When rough detectors give frequency-independent observation, and an exact finite test for general thickness. | [TeX](papers/IX.tex) · [ZIP](papers/IX.zip) | Repository preprint |
| [X. Schrödinger observation after deletions of linear volume growth](papers/X.pdf) | How much of a detector can be removed while preserving observation at the same time. | [TeX](papers/X.tex) · [ZIP](papers/X.zip) | Repository preprint |

[Proof checks, prior work and limitations](papers/REVIEW.md) · [File checksums](papers/SHA256SUMS)

Papers I–VIII were submitted to [Hexagon](https://hexagonmath.org/) on 25 December 2026 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The identifiers are submission receipts. Public availability on Hexagon depends on moderation. The papers were primarily AI-generated. No human verification or external peer review is claimed. Papers I–VI consolidate the earlier drafts retained at the repository root.

<details>
<summary>Reproduce the calculations and figures</summary>

The [animation generator](animations.py) writes self-contained SVGs with a static view for reduced-motion preferences. It checks the spring paths and the noise-driven trajectory against direct integration. The spring illustrations were inspired by [Arnaldo González-Rodríguez](https://x.com/Arnaldo_AGITF/status/1250543477558894592) and [Steven Strogatz](https://x.com/stevenstrogatz/status/2136309230173061578). See also [Strogatz’s lecture on the aging spring](https://www.youtube.com/watch?v=0aOGndPFnEU).

Use Python 3.10 or newer with NumPy, SciPy, mpmath, SymPy and Matplotlib. Run without optimization so assertions remain active. The first command uses only the standard library.

~~~sh
python check_aging.py
python check_aging.py --test
python audit_checks.py
python check_sampling.py
python check_universality.py
python check_matrix.py
python check_geometry.py
python check_excitation.py
python check_loss.py
python check_observation.py
python check_thick_waves.py
python check_slices.py
python check_deletions.py
python figures.py
python reversal_figure.py
python animations.py
~~~

Compile each LaTeX source twice with pdfLaTeX, or run the following from the repository root.

~~~sh
latexmk -pdf papers/*.tex
~~~

</details>
