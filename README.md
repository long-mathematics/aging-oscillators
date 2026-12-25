# Aging oscillators

This project studies how a decreasing frequency changes oscillation counts, the time of the last crossing and the eventual drift of a scalar oscillator. The same equation, after rescaling, describes attractive zero-energy scattering on a half-line.

**[Read the manuscript](aging-laws.pdf)** · [LaTeX source](aging-laws.tex) · [Audit and literature comparison](AUDIT.md)

## What the formula predicts

For $x''+\omega^2 x=0$, set $\ell=-\omega/\omega'$ and choose the late time $T$ with $\omega(T)\ell(T)=1$. The transition width is $L=\ell(T)$. Theorem 1.1 uses the local derivative $\delta=\ell'(T)$ to choose a Bessel order $\nu=\delta/[2(1-\delta)]$. The formula controls the entire matrix mapping the centered terminal displacement and velocity to initial data. Its hypotheses include a bound on the variation of the local derivative. Monotone decay alone is insufficient.

For $\omega^2=\exp(-\varepsilon t^p)$ with fixed $p>0$, the matrix error is $O_p(\log^{-2}(1/\varepsilon))$ when the varying order is retained. The last zero of the bounded solution gives a sharp threshold. Any crossing after that time leads to monotone escape. Close to bounded data, that crossing can be arbitrarily late.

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
```

Compile with a standard TeX distribution using `latexmk -pdf aging-laws.tex`, or run pdfLaTeX twice. The PDF is included for convenience.

## Research status

Research manuscript with AI-generated mathematical arguments, text and checks. The audit is an internal rederivation and set of reproducible tests. External review and independent replication are welcome. The manuscript distinguishes unconditional results from consequences of recent preprints. No priority claim is made for the exact solvable models, the leading quarter-phase or the general use of Bessel matching.
