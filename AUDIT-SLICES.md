# Lossless observation on hyperplane slices

25 December 2026 · [Paper IX](papers/IX.pdf) · [Source](papers/IX.tex) · [Checks](check_slices.py) · [Overview](README.md)

**Verdict.** The slice theorem and reductions passed this internal audit. The unrestricted assertion remains unproved. The calculations below include a second choice of frequency measure and an alternative check of the transfer argument. This is AI-assisted work. There has been no independent external referee report, human verification or formal proof.

## Boundaries of the result

| Claim | Status |
| --- | --- |
| Free observation in every positive time with no frequency cutoff when the disk centers are thick in each of finitely many orientations with spanning normals | Theorem 1 |
| Uniform observation on shells of a sufficiently small fixed width in squared frequency, and time-integrable wave energy under the same hypothesis | Corollary 4 |
| Worst observation constant over detectors of a fixed minimum volume per unit cell | Theorem 5 identifies it with both the infimum and the limit of finite matrix minima |
| One open detector realizing that infimum for every time horizon, also for the stationary tests | Corollary 6 |
| Strictly positive limit for arbitrary measurable thickness in dimension at least two | Open here |
| A thick detector disproving observation | None found |

An example outside the theorem places a Cartesian product of positive-measure nowhere dense compact sets in each cell. Every nontrivial hyperplane disk contains a relatively open piece outside this detector. Lack of disks can occur even in the **observable** class. For example, repeat the same product periodically in the plane and apply [Le Balc’h and Martin](https://arxiv.org/abs/2304.08050) after scaling. Thus failure of the hypothesis cannot be used as a counterexample.

## Attacking the hyperplane proof

**Incorrect phase.** A frequency $\xi$ contributes the time phase $-t|\xi|^2+2tk\cdot\xi-t|k|^2$ and the time-window phase $-r(|\xi|^2-|k|^2)$. Completing the square gives the lower half-plane and the Gaussian at $-i\tau$. Counting the carrier phase twice would lose boundedness. The numerical test computes the physical integral with a nonsymmetric complex Fourier sum before comparing it with the completed square.

**Moving mask.** After the change to the actual center $z=y+2tk$, both the test set and the amplitude in the real boundary integral are independent of the carrier. Performing Plancherel at fixed $y$ would be invalid. The disk condition is used inside an integral over centers and tangential displacement, so no trace theorem for individual rough solutions is invoked. Null changes of the detector change the set of eligible centers only on a null set.

**Missing normal coordinate.** Writing $k=p+\lambda n$, the measured Fourier pair is $(p,|p|^2+\lambda^2)$. The absolute Jacobian is $2|\lambda|$. Both normal signs must be included. A direct use of unweighted Plancherel at $\lambda=0$ fails. Lemma 2 deals with the unweighted low part by Cauchy–Schwarz in time before integrating in $p$. Restricting to a single normal would also forfeit the large-frequency lower bound in directions tangent to its plane.

**Independent check with only the Jacobian weight.** The constant summand in the manuscript's carrier weight can in fact be dropped if one accepts a smaller low-frequency mass. Use just $|k\cdot n|$ and denote the modified mass and gradient densities by $D'_\xi,G'_\xi$. With $r=|\xi|$ put

$$
M'=\min\{r+h,1/(Th)\}.
$$

For $r\ge h$, choose a normal with $|\xi\cdot n|\ge c_*r$. In the lower box of Lemma 3 take the small constant below $c_*/4$ with a further dimensional reduction if needed. The normal weight is then at least $c_*r/2$. Restrict the radial length to a small multiple of $\min(h,1/(Tr))$. This gives $D'_\xi\ge c h^d M'$. For $r<h$, choose any normal and a ball of radius $h/8$ about $\xi\pm hn/2$, using the sign of $\xi\cdot n$. There the weight is at least $3h/8$ and both multipliers stay bounded below for small $h$. This gives the same bound. The unrestricted Gaussian estimate gives $G'_\xi\le C h^{d+2}(r+h)$, and the exact two-branch substitution gives $G'_\xi\le C h^{d+1}/T$. Thus $G'\le C h^2D'$ and $D'\ge c h^{d+1}$. The same time cost follows. This derivation avoids any division by the normal variable.

**Thickness after modulation.** The gradient bound is for the function after modulation by $e^{-ik\cdot y}$. It is needed only after integration over carriers and normals. The error in averaging the translated squared modulus over a cube is bounded by $\sqrt d L\sqrt{DG}$. The uniform ratio estimate in Lemma 3 permits a fixed $h$ independent of the data and the horizon. Keeping only the absolute lower bound on $D$ and the absolute upper bound on $G$ would lose this uniformity.

**Short times.** The Poisson mass of the central half of the interval is bounded below by a constant times $T$ with $h$ fixed. The boundary cost grows like $1/T$. Balancing them produces $\exp(-C\log(e/T)/T)$ for the lower bound on squared observation. No sharpness is asserted. The regularized logarithm is bounded on each mapped disk for fixed parameters. After taking the boundary limit and then removing the regularization, the remaining integrals have nonnegative integrands.

**Wave application.** Uniform observation on $[0,1]$ gives the stationary bound for all real spectral parameters by Duhamel. The thick-center condition implies thickness of the detector by slice differentiation. These are precisely the two geometric inputs for the velocity and mixed energy argument in [Paper VII](papers/VII.pdf). The result uses one extra derivative. It concerns homogeneous energy when mass is zero.

## Testing the unrestricted reduction

- **Normalization.** On the side-$N$ torus the mode norm is $N^{d/2}$. The spatial factor in the matrix is $N^{-d}$. A full detector gives $T$ times the identity. Spatial and temporal phases have opposite signs.
- **Transfer to Euclidean space.** The slowly varying envelope is allowed to grow only after fixing the finite polynomial. The error need not be uniform in its largest mode. Equivalently one can choose an envelope with compact Fourier support. The translates in frequency then become disjoint, exactly normalizing the initial mass, and the projected modes remain inside any prescribed open shell for sufficiently large envelope size.
- **Reverse transfer.** Smooth compact Fourier support is dense on the Euclidean side. Fix it before the torus size grows. The expanding box is centered and has integer vertices, also for odd side lengths. The fixed bandwidth eventually lies inside the index cutoff. Translated Schwartz tails give uniform summability of unit-cell suprema for both the periodized density and its gradient. This summability is essential since a uniform error per cell alone would grow with the box volume.
- **Rounding.** The minimum of a linear functional over fractional cell occupancies is attained by filling subcubes in order of increasing average. Only one fractional subcube needs rounding per cell. Boundary deletion preserves admissibility even when $\eta=1$. The count and the energy-center patterns in the shell test are finite.
- **Order of limits.** Each finite minimum bounds the Euclidean infimum from above. The reverse direction works for every sufficiently large side, proving convergence without monotonicity. Strict positivity at each finite size does not imply a positive infimum.
- **Universal detector.** Every finite pattern can be copied with unit-cell translations. The chosen data may depend on the horizon. Only the detector is common to all horizons. Independent full-support sampling realizes every pattern almost surely by countably many applications of independent trials. No uniform lower bound on the ball radii follows.
- **Moving detectors.** The fast translation in one additional dimension moves the center a distance $Vt$. The envelope has finite but unbounded spatial extent. Translation continuity acts on an integrable test function extended by zero, with the detector kept bounded. Pointwise convergence of individual moving sections is unnecessary.
- **Single-cap obstruction.** For uniform shell data the best Gaussian cap has squared mass at most a constant times $(h/R)^{d-1}$. This bounds what the single-cap lower estimate can certify. Even full observation has this cap behavior.

## Priority comparisons

The search covered arXiv titles, abstracts and full text, alphaXiv, OpenAlex, web results and indexed Hexagon pages. Terms included observable thick sets, moving controls, measurable hyperplane slices, annular uncertainty, rough periodic observations, optimal sensor design and pseudo-ergodic patterns.

| Source | Relevant overlap |
| --- | --- |
| [Martin and Pravda-Starov](https://arxiv.org/abs/2007.04096), [Huang, Wang and Wang](https://arxiv.org/abs/2003.11263), [Su, Sun and Yuan](https://arxiv.org/abs/2309.00963) | Thickness as a necessary condition and the one-dimensional theory. Products involving a whole Euclidean factor can already follow by partial Fourier transform. |
| [Täufer](https://arxiv.org/abs/2206.10204), [Le Balc’h and Martin](https://arxiv.org/abs/2304.08050), [Burq and Zworski](https://ahl.centre-mersenne.org/item/AHL_2019__2__331_0/) | Periodic open sets and rough planar periodic or toral observation. Constants for a fixed periodic detector need not be uniform over periods and geometries. |
| [Green and Kleinhenz](https://arxiv.org/abs/2604.11695), [Le Balc’h and Yu](https://arxiv.org/abs/2602.18371) | Comb control and thickness at shrinking scales. The slice sets can have macroscopic gaps arbitrarily far out and need no continuous positive minorant. |
| [Miller](https://arxiv.org/abs/math/0402058), [Burq and Zhu](https://arxiv.org/abs/2509.23965) | The stationary criterion is classical. Rough observability on fixed compact tori and uniform estimates over growing periods are distinct questions. |
| [Privat, Trélat and Zuazua](https://arxiv.org/abs/1211.5655), [Davies](https://arxiv.org/abs/math/0008136) | Optimizing observation over measurable subsets, spectral approximations and universal finite patterns are precedents. Here both detector and state minimize and one open detector realizes the worst constant for all horizons. |
| [Paper VII](papers/VII.pdf), [Paper VIII](papers/VIII.pdf) | The complex translation and logarithmic inequality have direct antecedents in the series. The new step proposed here is summing carriers with the time frequency replacing one spatial coordinate. |

No earlier theorem with the same nonperiodic slice hypothesis or the exact growing-torus minimum formula was identified. This is a provisional comparison. There is no claim of priority for the individual Fourier, selection, transference or pattern arguments.

## Computation

Run [check_slices.py](check_slices.py) with Python 3 and NumPy. The checks cover 12 space-time identities, 27 changes of variables, spherical cap averages in dimensions 2, 3 and 5, and all 1,296 planar patterns at side two, half coverage and time one half. Each matrix has 81 modes. Double precision gives a minimum of approximately 0.04719712505917. Direct quadrature of the minimizing wave agreed to within 0.000000000001. This is a consistency test, with no certified eigenvalue bounds or extrapolation to large sizes.
