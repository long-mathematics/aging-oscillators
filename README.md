# Aging oscillators

When does a weakening spring stop oscillating? The last zero of the **bounded solution** gives a sharp threshold. Any solution crossing zero after that time escapes monotonically. Its crossing can occur arbitrarily late if the initial data are close to those of the bounded solution.

**[Read the manuscript](aging-laws.pdf)** · [LaTeX source](aging-laws.tex) · [Audit and literature comparison](AUDIT.md)

**[Companion on resonance sampling](resonance-sampling.pdf)** · [LaTeX source](resonance-sampling.tex) · [Proof audit and priority check](AUDIT-SAMPLING.md)

## How often does the last-zero ordering reverse?

Fix nonzero initial data for each stretched-exponential spring. Sample the exact parameters at which the spring with exponent $p_0$ has a bounded solution for its chosen data. For any finite family of distinct exponents $0<p_i<p_0$, the other springs' phase offsets modulo $\pi$ are jointly uniform along this sequence. Their centered and scaled last zeros have a product limiting law.

This removes the exceptional set in the main manuscript's reversal result. For every pair $0<p_1<p_0$, write $R$ for the last-zero time of the first spring divided by that of the second. The ratio has lower limit zero and upper limit infinity. To measure the rare reversals, sample $\varepsilon$ uniformly on $[E,2E]$. For example, when $p_0=1$ and $p_1=1/2$,

$$
\Pr(R>1)\sim\frac{3E}{32\log^2(2/E)}\qquad(E\to0^+).
$$

For every pair the conditional tail $\Pr(R>a\mid R>1)$ is asymptotic to $1/a$ with uniform relative error for $a\ge1$. The exact resonance sequence and the continuous sampling interval answer different questions.

**Why the derivative estimates matter.** For exponents 2 and 1 with horizontal initial data, the leading approximation predicts the same phase at every resonance. A logarithmic correction breaks that pattern. Sections 3–4 of the companion construct a smooth equation for the exact resonance locations and control the derivatives needed to prove cancellation. Section 2 gives an all-orders expansion of the centered connection matrix for fixed stretched exponentials.

## Where leading WKB loses accuracy

Consider the aging spring

$$
x''(t)+\omega(t)^2 x(t)=0,\qquad \omega(t)^2=e^{-\varepsilon t^p}.
$$

Leading WKB tracks the oscillations while the frequency changes little during a cycle. The figure shows the exact bounded solution of the exponential model and two approximations in scaled time. The WKB curve places the last zero within 0.021 scaled time units, then grows without bound. The exact solution approaches one.

![Comparison of the exact bounded Bessel solution, leading WKB and a two-term expansion at infinity. WKB agrees on the left but grows away from the other curves after the transition.](figures/transition.svg)

The last zero is at $s=-\log j_{0,1}$, where $j_{0,1}$ is the first positive zero of the order-zero Bessel function. The vertical dotted line marks the equality of the two time scales. Even in the exactly solvable case these events occur at different times.

## How the methods fit together

![Renormalization selects a Bessel model. Liouville–Green phase control and Volterra tail bounds combine in the connection theorem, which gives the zero count, sharp cutoff and escape law.](figures/methods.svg)

Renormalization compares the inverse angular frequency with the time it takes the log frequency to change by one unit at its current rate. Their late equality selects a center $T$ and a width $L$.

$$
\ell(t)=-\frac{\omega(t)}{\omega'(t)},\qquad
\omega(T)\ell(T)=1,\qquad L=\ell(T).
$$

In scaled time $s=(t-T)/L$, the tangent approximation to the aging scale selects a frequency profile and a Bessel order.

$$
\delta=\ell'(T),\qquad
h_\delta(s)=(1+\delta s)^{-1/\delta},\qquad
\nu=\frac{\delta}{2(1-\delta)}.
$$

At $\delta=0$ the profile is $h_0(s)=e^{-s}$. Section 1.1 proves why these profiles keep their shape when the observation time and scale change. Retaining the local order captures the first correction even when the limiting order is zero.

| Question | Method and contribution |
| --- | --- |
| How do many oscillations accumulate? | WKB integrates the phase. The Liouville transformation controls the accumulated error. |
| What happens during the last few oscillations? | The Bessel model follows the transition through the loss of adiabaticity. |
| What fixes the eventual displacement and drift? | Volterra integral equations normalize two solutions at infinity and bound the tail error. |
| How many zeros are there? | Sturm separation and a continuously tracked Prüfer angle determine the integer count. |
| Why can the last crossing be so late? | The Wronskian gives the terminal slope. As that slope approaches zero, the crossing time can diverge, just as a scattering length can near resonance. |

**Theorem 1.1** connects the two initial data to the centered terminal displacement and velocity. For fixed $p>0$ the stretched-exponential matrix error is $O_p((\log(1/\varepsilon))^{-2})$. The general theorem requires quantitative control of the variation of the aging scale. Monotone decay alone is insufficient.

## Which constants are transcendental?

For nonzero rational $\delta$ in the comparison range, the scaled model cutoff and the gap from the integral threshold are transcendental. The exponential limit is different. Siegel's theorem gives transcendence of $j_{0,1}$. Whether $\log(j_{0,1}/2)$ is transcendental remains unresolved here. Section 7 separates unconditional results from consequences of recent preprints.

## Guide to the manuscript

| Section | Subject |
| --- | --- |
| 1–2 | Connection formula, global error and separate slope theorem |
| 3 | Sharp threshold, exact lifted zero count and near-resonant escape |
| 4–5 | Stretched exponentials, first corrections, other laws and reversal of last-zero ordering |
| 6 | Rational certificate for the printed example of Krisner and Troy |
| 7 | Arithmetic of the cutoff constants and limits of current deductions |
| 8 | Related work, critical Bessel endpoint and verification |

## Reproduce the checks

Use Python 3.10 or later without optimization. The first command uses only the standard library. The numerical checks require NumPy, SciPy and mpmath.

```sh
python check_aging.py
python check_aging.py --test
python audit_checks.py
python check_sampling.py
```

The vector figures are included. To regenerate the PDF and SVG versions, run `python figures.py` with Matplotlib, NumPy and SciPy installed. Compile both papers with a standard TeX distribution using `latexmk -pdf aging-laws.tex resonance-sampling.tex`, or run pdfLaTeX twice on each source. Both PDFs are included.

## Research status

Research drafts with AI-generated mathematical arguments, text and checks. The audit is an internal rederivation and set of reproducible tests. External review and independent replication are welcome. The manuscript distinguishes unconditional results from consequences of recent preprints. No priority claim is made for the exact solvable models, the leading quarter-phase or the general use of Bessel matching.
