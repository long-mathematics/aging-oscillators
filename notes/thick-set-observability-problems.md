# Observing Schrödinger waves from thick sets in the plane: two open problems

*Research brief, 25 December 2026. Self-contained. Written so that another mathematician or AI can start work from this file alone.*

**The two problems in one line each**

- **Problem 1 (uniform small deletions).** If a set $E\subset\mathbb R^2$ fills only a tiny fraction of every unit cell, can a Schrödinger wave of arbitrarily high frequency still keep almost all its mass on $E$? We want a bound that does not depend on the frequency $R$. We have one that loses only $(\log\log R)^{1/2}$.
- **Problem 2 (main goal).** Is every thick measurable set in the plane observable for the free Schrödinger equation?

Problem 1 in its weak form is exactly Problem 2 for sets of density close to one.

**Reliability.** The project papers and the new estimate in Section 5 are primarily AI-generated. None has been verified by a human or refereed. Check anything you rely on. If you find an error, that is a useful result.

**Contents.** 1 Definitions · 2 The problems · 3 Known results · 4 Our earlier theorems · 5 The $\log\log$ estimate, with proof · 6 Where the loss is · 7 What a counterexample must look like · 8 Traps · 9 Suggested attacks · 10 Links

---

## 1. Definitions

- $U(t)=e^{it\Delta}$ on $L^2(\mathbb R^d)$, with the unitary Fourier transform of phase $-ix\cdot\xi$.
- Observed mass: $\mathcal O_T(S,f)=\int_0^T\lVert \mathbf 1_S U(t)f\rVert_2^2\thinspace dt$.
- $S$ is **observable in time $T$** if $\mathcal O_T(S,f)\ge c\lVert f\rVert_2^2$ for all $f\in L^2$, with some $c>0$.
- $S$ is $(L,\eta)$-**thick** if $|S\cap Q|\ge\eta L^d$ for every axis-parallel cube $Q$ of side $L$. It is **thick** if this holds for some $L>0$, $\eta>0$.
- $S$ is $\eta$-**admissible** if $|S\cap(j+[0,1)^d)|\ge\eta$ for every $j\in\mathbb Z^d$. After rescaling space (and time parabolically), every thick set is admissible for some $\eta$.
- Worst constant: $c_d(T,\eta)=\inf\lbrace \mathcal O_T(S,f): S\ \eta\text{-admissible},\ \lVert f\rVert_2=1\rbrace$.
- **Shell:** $\lbrace \xi:\ \lvert|\xi|^2-R^2\rvert\le W\rbrace$, with $W$ fixed and $R\to\infty$. Its actual thickness is about $W/R$.
- **Rectangle density** (in $\mathbb R^2$): $\kappa_R(E)$ is the supremum of $|E\cap\tau|/|\tau|$ over all $1\times R$ rectangles $\tau$, in every direction. If $E$ has density at most $\kappa$ in every unit cell, then $\kappa_R(E)\le C\kappa$.

Constants $C,c$ never depend on $R$, $f$ or the set unless stated.

---

## 2. The problems

### Problem 1: uniform small deletions in the plane

**Strong form.** Fix $W$. Find $\varepsilon(\kappa)\to0$ as $\kappa\to0$, independent of $R$, such that

$$
\operatorname{supp}\widehat f\subset\lbrace \lvert|\xi|^2-R^2\rvert\le W\rbrace 
\quad\Longrightarrow\quad
\int_E|f|^2\le\varepsilon(\kappa_R(E))\thinspace \lVert f\rVert_2^2 .
$$

Any $\varepsilon(\kappa)\to0$ is enough. The natural guess is $C\sqrt\kappa$. The current bound is $C(\kappa\log\log R)^{1/2}$ (Theorem A below).

**Weak form.** Show that $c_2(T,1-\kappa_0)>0$ for some $\kappa_0>0$ and $T>0$. Equivalently, there are $\kappa_0,\delta,T>0$ such that

$$
\int_0^T\negthinspace \negthinspace \int_E|U(t)f|^2\thinspace dx\thinspace dt\le(1-\delta)\thinspace T\thinspace \lVert f\rVert_2^2
$$

for every $f\in L^2(\mathbb R^2)$ and every $E$ with density at most $\kappa_0$ in each unit cell. So we only need to exclude *almost complete* concentration on $E$.

**How they relate.** Strong implies weak, for every $T$ with $\kappa_0=\kappa_0(T)$, by the time filter in Section 5.6. The weak form is all that observability needs. A counterexample to the strong form would **not** by itself disprove the weak form or Problem 2.

### Problem 2: the main goal

**Is every thick measurable $S\subset\mathbb R^2$ observable in some finite time?** The stronger version asks for every $T>0$. The same questions are open in $\mathbb R^d$, $d\ge2$.

By Paper IX (Section 4.3 below), the following are equivalent in each dimension:

1. Every thick set is observable in some finite time.
2. For every $\eta\in(0,1]$ there is $T$ with $c_d(T,\eta)>0$.
3. For every $\eta$ there are $\delta,c>0$ such that $\lVert\mathbf 1_Sf\rVert_2^2\ge c\lVert f\rVert_2^2$ for all $\eta$-admissible $S$, all $\lambda\in\mathbb R$, and all $f$ with $\operatorname{supp}\widehat f\subset\lbrace \lvert|\xi|^2-\lambda\rvert<\delta\rbrace$.
4. For every $\eta$ there is $T$ such that the finite matrix minima $m_N(T,\eta)$ stay bounded below as $N\to\infty$.

Consequences:

- **To prove Problem 2,** you may assume $S$ is a union of small grid cubes and look for a bound uniform in the grid. Qualitative observability of every thick *open* set would also suffice.
- **To disprove it,** you need only a sequence: some $\eta>0$, admissible sets $S_k$, times $T_k\to\infty$ and unit $f_k$ with $\mathcal O_{T_k}(S_k,f_k)\to0$. These can be glued into one bad set. One-dimensional *moving* detectors that do this for arbitrarily long times are also enough (Section 4.3). A failure at one fixed $T$ would disprove only the every-time version.

---

## 3. What is known (primary sources)

| Source | Result used here |
| --- | --- |
| Martin, Pravda-Starov, [arXiv:2007.04096](https://arxiv.org/abs/2007.04096) | Thm 2.6: thickness is **necessary** in every dimension. Thm 2.7: thickness is **sufficient for $d=1$**, for large times. Prop. 2.11: a stronger segment condition suffices in $\mathbb R^d$ for a neighbourhood of the set. |
| Huang, Wang, Wang, [arXiv:2003.11263](https://arxiv.org/abs/2003.11263) | Thm 1.1: for $d=1$, observable at some time if and only if thick. |
| Su, Sun, Yuan, [arXiv:2309.00963](https://arxiv.org/abs/2309.00963) | For $d=1$, thick sets are observable at every $T>0$, also with bounded continuous potentials. |
| Green, Kleinhenz, [arXiv:2604.11695](https://arxiv.org/abs/2604.11695) | Page 4, Question 1: is every bounded, uniformly continuous, relatively dense *weight* on $\mathbb R^d$ observable? Question 2: polynomial decay of damped waves. They also prove observability under a comb geometric control condition and for some product sets. |
| Le Balc'h, Martin, [arXiv:2304.08050](https://arxiv.org/abs/2304.08050) | Thm 1.2: in $\mathbb R^2$, every **periodic** measurable set of positive measure is observable in every time. The constant depends on the set. They record that sufficiency of thickness is open for $d\ge2$. |
| Täufer, [arXiv:2206.10204](https://arxiv.org/abs/2206.10204) | Nonempty periodic open sets in $\mathbb R^d$ are observable in every time. |
| Wang, Wang, Zhang, [arXiv:1606.05861](https://arxiv.org/abs/1606.05861) | Sets whose complement has finite measure. |
| Le Balc'h, Yu, [arXiv:2602.18371](https://arxiv.org/abs/2602.18371) | Observability when the set has density above some $\gamma<1$ in balls whose radii shrink like $\lvert x\rvert^{-1}$ or faster. |
| Burq, Zhu, [arXiv:2509.23965](https://arxiv.org/abs/2509.23965) | Rough space-time observation sets on fixed tori. |
| Miller, [arXiv:math/0402058](https://arxiv.org/abs/math/0402058) | Observability is equivalent to a resolvent (stationary) estimate. |
| Wan, Zhang, [arXiv:2511.10358](https://arxiv.org/abs/2511.10358) | On the **lattice** $\mathbb Z^2$ the analogue is **false**, even at density arbitrarily close to one (see Section 8). |

For Problem 1:

| Source | Result used here |
| --- | --- |
| Carbery, Seeger, *Q. J. Math.* 51 (2000), [preprint](https://people.math.wisc.edu/~aseeger/papers/brweight.pdf) | Weighted $L^2$ bounds for thin annuli in the plane, with powers of $\log(1/\delta)$. After rescaling, $\delta=R^{-2}$. The version of Theorem A with $(\log R)^{1/2}$ is essentially theirs. |
| Carbery, Iliopoulou, Wang, [arXiv:2302.11877](https://arxiv.org/abs/2302.11877) | Thm 1.2 with $n=2$: for sets, $\int_E\lvert f\rvert^2\le C_\epsilon R^{\epsilon}\kappa^{2/3}\lVert f\rVert^2$. So only $\kappa\ge R^{-c}$ is at issue. |
| Kim, Ko, [arXiv:2511.04503](https://arxiv.org/abs/2511.04503) | Weighted square function and wave envelope estimates for canonical caps, with $R^\epsilon$ losses. |
| Bennett, Carbery, Soria, Vargas, *Math. Ann.* 336 (2006), and Orponen, [arXiv:1402.4960](https://arxiv.org/abs/1402.4960) | A related weighted inequality on the circle in which the logarithm is sometimes necessary. It uses different averages. |
| Hao, Wang, Zhang, [arXiv:2610.27659](https://arxiv.org/abs/2610.27659) | Log-free Mizohata–Takeuchi for planar sets of bounded complexity. |
| Cairo, [arXiv:2502.06137](https://arxiv.org/abs/2502.06137) | The general Mizohata–Takeuchi conjecture is false, with a logarithmic blow-up. |

A search on 25 December 2026 found no proof or counterexample for either problem. It was not exhaustive. In particular we have not been able to read the 2006 *Math. Ann.* paper directly, or Carbery's 2019 lecture slides on weighted Bochner–Riesz inequalities, which appear to mention a necessary $\log\log(1/\delta)$ term for radial weights in some inequality. Check both before claiming priority or sharpness.

---

## 4. Our earlier theorems

Repository: [long-mathematics/aging-oscillators](https://github.com/long-mathematics/aging-oscillators). Theorem numbers refer to the PDFs linked in Section 10. Statements are lightly condensed.

### 4.1 Paper VII: moving windows

**Corollary 3.3.** For bounded uniformly continuous $a:\mathbb R^d\to[0,1]$, these are equivalent: (1) for some $L,\eta>0$, $\int_Qa\ge\eta|Q|$ for every cube $Q$ of side $L$; (2) for some $T>0$, $\int_0^T\lVert aU(t)f\rVert_2^2dt\ge c\lVert f\rVert_2^2$ for all $f$; (3) the same for every $T>0$, even when observation is restricted to any time weight of integral at least $\mu>0$, with a constant depending on $\mu$ but not on the weight.

This answers Green–Kleinhenz Question 1. It also covers any set containing a ball of a fixed radius in every cube of a fixed side (Theorem 3.2).

**Method.** Use a window $b$ moving at the group velocity of each frequency $k$:

$$
F(t,k,y)=e^{i|k|^2t}\int U(t)f(x)\thinspace e^{-ik\cdot x}\thinspace b(x-y-2tk)\thinspace dx .
$$

The shift removes the linear phase, so $F$ extends holomorphically to the lower half-plane in $t$. Averaging Jensen's inequality over $(k,y)$ then bounds the observed mass below.

**Why it stops.** Real-time observation needs $\operatorname{supp}b+A\subset S$ for a thick set $A$ of centres. A thick set with empty interior has no such window.

### 4.2 Paper VIII: polynomial loss for every thick set

**Lemma 2 (transport).** Suppose $\lVert f\rVert=1$, $\widehat f$ has compact support, and $c-v\cdot\xi\ge0$ there. Put $H=\mathcal F^{-1}(e^{-(c-v\cdot\xi)}\widehat f)$ and $D=\lVert H\rVert^2$. If $\int\mathbf 1_S(x-tv)|H(x)|^2dx\ge qD$ for every real $t$, with $0<q\le1$, then $\int_S|f|^2\ge(D/2)^{1/q}$.

**Theorem 3 (shells).** Let $S$ be $(L,\eta)$-thick, $h>0$, $R\ge0$, $q=\eta-dLh/2>0$. If $\operatorname{supp}\widehat f\subset\lbrace R^2-2h^2\le|\xi|^2\le R^2\rbrace$, then

$$
\lVert f\rVert^2\le\big[C_d(1+R/h)^{d-1}\big]^{1/q}\int_S|f|^2 .
$$

So statement 3 in Problem 2 holds for *every* thick set with a constant polynomial in $R$. The whole difficulty is removing the dependence on $R$.

**Why it stops.** The proof uses one Gaussian frequency cap. For $\widehat f$ of constant modulus on the shell, the best cap has squared mass at most $C(h/R)^{d-1}$ (Paper IX).

### 4.3 Paper IX: slices, finite test, gluing, moving detectors

**Theorem 1 (slices).** For a unit vector $n$, let $A_n$ be the set of $y$ such that the disk of radius $\rho$ about $y$ in the hyperplane $y+n^\perp$ lies in $S$ up to a null set. If $A_n$ is $(L,\eta)$-thick for every $n$ in a finite spanning set of unit vectors, then for $0<T\le1$

$$
\mathcal O_T(S,f)\ge\exp\negthinspace \Big(-\frac{C\log(e/T)}{T}\Big)\lVert f\rVert_2^2 .
$$

In the plane this covers sets built from segments of a fixed length, possibly with empty interior.

**Theorem 5 (finite test and gluing).** On the torus of integer side $N$, divide each unit cell into $N^d$ equal cubes and select exactly $\lceil\eta N^d\rceil$ in each cell; let $B$ be their union. With $p_j=2\pi j/N$, $|j|_\infty\le N^2$, put

$$
M_{jk}(B)=N^{-d}\int_Be^{i(p_k-p_j)\cdot x}dx\int_0^Te^{-it(|p_k|^2-|p_j|^2)}dt .
$$

Let $m_N(T,\eta)$ be the minimum least eigenvalue over all choices of $B$. Then

$$
c_d(T,\eta)=\inf_Nm_N(T,\eta)=\lim_{N\to\infty}m_N(T,\eta),
$$

and each $m_N(T,\eta)>0$. If $c_d(T,\eta)=0$, a single admissible open set fails observation in time $T$. If $c_d(j,\eta)=0$ for every positive integer $j$, a single admissible open set fails in every finite time.

**Stationary version.** The same holds for $\inf\lVert\mathbf 1_Sf\rVert_2^2$ over admissible $S$, unit $f$ supported in a shell $\lbrace \lvert|\xi|^2-\lambda\rvert<\delta\rbrace$, and $\lambda\in\mathbb R$. This infimum is positive for some $\delta>0$ if and only if $c_d(T,\eta)>0$ for some finite $T$.

**Moving detectors (Paper IX, Section 5).** If $E\subset[0,T]\times\mathbb R^{d-1}$ is measurable and almost every slice $E_t$ is $\eta$-admissible, then

$$
\int_0^T\lVert\mathbf 1_{E_t}U_{d-1}(t)f\rVert_2^2\thinspace dt\ge c_d(T,\eta)\lVert f\rVert_2^2 .
$$

So a sequence of moving detectors on the *line*, each filling a fraction at least $\eta$ of every unit interval at almost every time, with observed mass tending to zero, would give $c_2(T,\eta)=0$.

### 4.4 Paper X: deletions of linear volume

**Theorem 2.** Let $d\ge2$. Assume $\mathcal O_T(D,f)\ge b\lVert f\rVert_2^2$ for all $f$, and $|(D\setminus S)\cap Q_r|\le Ar$ for every cube $Q_r$ of side $r\ge1$. Then $S$ is observable in the same time. If $S$ is $(L,\gamma)$-thick, the constant is at least $c(1+A)^{-C}$, with $c,C$ depending only on $d,T,b,L,\gamma$.

**Theorem 5 (same state).** With fixed thickness of $S$ and the same deletion bound, any unit $v$ satisfies: $\mathcal O_T(D,v)\ge b$ implies $\mathcal O_T(S,v)\ge c(1+A)^{-C}$.

**Lemma 3 (concentration forces a cap).** Fix $W$, and let $\operatorname{supp}\widehat g$ lie in the shell with $R$ large. Put $m(g)=\sup_k\lVert\widehat g\rVert_{L^2(B(k,1))}$ and $n=d-1$. If $|E|\le AR$ with $A\ge1$, then for $1\le H\le R$ and suitable $q>1$, $a>0$,

$$
\int_E|g|^2\le C_W\Big(A^{1-1/q}H^{-a}\lVert g\rVert_2^2+A^{1/2}H^{n}m(g)\lVert g\rVert_2\Big).
$$

**Why it stops.** A set of density $\kappa$ has volume $\kappa r^2$ in a square of side $r$, not $Ar$. Papers X and Section 5 are not comparable: X allows whole strips to be deleted, and Section 5 allows quadratic volume.

---

## 5. The $\log\log$ estimate, with proof

This is new. It is written out in the working note *Planar Schrödinger observation after deletions of small density* ([PDF](https://github.com/long-mathematics/aging-oscillators/blob/main/notes/density-deletion.pdf) · [TeX](https://github.com/long-mathematics/aging-oscillators/blob/main/notes/density-deletion.tex)). The proof is repeated here so that this file is self-contained. Here $d=2$. Constants depend on $W$.

### 5.1 Statements

For $V\in L^2_{\rm loc}(\mathbb R^2)$ let $A_R(V)=\sup_\tau\big(|\tau|^{-1}\int_\tau|V|^2\big)^{1/2}$ over all $1\times R$ rectangles.

**Theorem A.** If $\operatorname{supp}\widehat f\subset\lbrace \lvert|\xi|^2-R^2\rvert\le W\rbrace$, $R\ge1$, then

$$
\int|V||f|^2\le C\thinspace (\log\log(10+R))^{1/2}A_R(V)\thinspace \lVert f\rVert_2^2 .
$$

In particular $\int_E|f|^2\le C(\kappa_R(E)\log\log(10+R))^{1/2}\lVert f\rVert_2^2$. Conversely, for $W$ large enough some unit $f$ has $\int_E|f|^2\ge c\thinspace \kappa_R(E)$.

**Theorem B (no loss for regular sets).** Suppose $|E\cap Q|\le\kappa$ for every unit square, and let $\omega_E(h)=\sup_{|y|\le h}\sup_Q\lVert\mathbf 1_E(\cdot+y)-\mathbf 1_E\rVert_{L^2(Q)}$. Then

$$
\int_E|f|^2\le C\Big(\kappa+\sum_{0\le j\le\log_2(2+R)}\omega_E(2^{-j})\Big)\lVert f\rVert_2^2 .
$$

**Theorem C (time form).** Let $E=D\setminus S$ have density at most $\kappa$ in every unit square, and let $\operatorname{supp}\widehat f\subset B(0,\rho)$, $\rho\ge1$. Then

$$
\mathcal O_T(S,f)\ge\mathcal O_T(D,f)-C_T(\kappa\log\log(10+\rho))^{1/2}\lVert f\rVert_2^2 .
$$

The loss can be replaced by the sum in Theorem B (with $C_T$ extra terms). With $D=\mathbb R^2$, this proves the weak form of Problem 1 for frequencies up to $\exp\exp(c_T/\kappa)$.

**Corollary.** Put a square of fixed side $s$ anywhere in each unit cell, and in each put a scaled copy of $C\times C$, where $C$ is a Cantor set of measure $1-\kappa$ obtained by removing at stage $n$ centred gaps of length $\kappa2^{-2n-1}$. For $\kappa\le\kappa_0(s,T)$ the union is observable in time $T$. It has empty interior and contains no segment, so Paper IX does not apply.

### 5.2 Set-up

Replace $|V|$ by $V\ge0$, bounded. If $R\le C_W$ the claim is easy, so let $R$ be large. Fix a large constant $K=K(W)$.

- **Quarter-arcs.** Split the circle into four quarter-arcs. As $V\ge0$, $\int V|f|^2\le4\sum\int V|f_q|^2$, so assume $f$ lives over one quarter-arc. This removes nearly opposite directions.
- **Arcs.** At level $n$ use $2^n$ arcs of width $w_n=\frac\pi22^{-n}$. Let $f_I$ be the part of $f$ over $I$. Stop at level $n_1$, where $R2^{-n_1}\in[K,2K)$. The letter $k$ denotes a level-$n_1$ arc and its centre direction.
- **Whitney pairs.** Write $I\sim_nJ$ if $I,J$ are level-$n$ arcs with gap at least $16w_n$ whose parents have gap less than $16w_{n-1}$. The gap is then at most $C_0w_n$, each $I$ has $O(1)$ partners, and

  $$
  |f|^2=\sum_n\sum_{I\sim_nJ}f_I\overline{f_J}+\sum_{I,J\text{ close, level }n_1}f_I\overline{f_J}.
  $$

- **Tiles.** For $I$ of level $n$ with centre $e$, put $r=2^n$ and tile the plane by $1\times r$ rectangles $T$ with long side along $e$.
- **Densities.** Let $\mathsf w_k(y)=R^{-1}(1+|y\cdot k^\perp|+|y\cdot k|/R)^{-10}$ and $D_k=|f_k|^2\ast \mathsf w_k$. The spectrum of $f_k$ fits in a $C\times C/R$ rectangle, so $|f_k|^2\le CD_k$. For a set $\mathcal I$ of directions put $D_{\mathcal I}=\sum_{k\in\mathcal I}D_k$, and let $D=\sum_kD_k$. Then $\int D\le C\lVert f\rVert_2^2$.

The close pairs cost at most $C\sum_k\int|f_k|^2(\mathsf w_k\ast V)\le CA_R(V)\lVert f\rVert_2^2$.

### 5.3 Three lemmas

**Lemma 1 (bilinear bound on a tile).** For $I\sim_nJ$, a tile $T$ of $I$, and *every* $x\in T$: $\int_T|f_If_J|^2\le C\thinspace r\thinspace D_I(x)D_J(x)$.

*Proof.* Localize with $\phi_T$, a Schwartz function adapted to $T$ whose Fourier transform is supported in the dual $1\times r^{-1}$ box. The spectra of $\phi_Tf_I$ and $\phi_Tf_J$ stay in a shell $\lvert|\xi|^2-R^2\rvert\le CR/r$ and stay separated in angle by at least $c/r$. For fixed $\zeta$, the map $\xi\mapsto(|\xi|^2,|\zeta-\xi|^2)$ has Jacobian at least $cR^2/r$ on the overlap of the first spectrum with $\zeta$ minus the second, and its image has area at most $C(R/r)^2$. So the overlap has area at most $C/r$. Plancherel and Cauchy–Schwarz give $\int_T|f_If_J|^2\le\frac Cr\lVert\phi_Tf_I\rVert^2\lVert\phi_Tf_J\rVert^2$. The pieces $\phi_Tf_k$ have boundedly overlapping spectra, so $\lVert\phi_Tf_I\rVert^2\le C\sum_{k\subset I}\int|\phi_T|^2D_k$. For $k\subset I$ or $k\subset J$ the angle to $e$ is at most $C/r$, so $D_k$ is essentially constant on $T$, up to polynomial tails. Hence $\lVert\phi_Tf_I\rVert^2\le CrD_I(x)$, and the same for $J$. ∎

**Frequency boxes.** For $I\sim_nJ$, differences $m=\xi-\eta$ of the two spectra satisfy $|m\cdot e^\perp|\sim Rw_n$ and $|m\cdot e|\le CRw_n^2$. Let $P_I$ be a smooth multiplier equal to one there and supported in a slightly larger box, so $\int Vf_I\overline{f_J}=\int(P_IV)f_I\overline{f_J}$. The size of $m$ determines $n$ up to $O(1)$, and its direction then determines $I$ up to $O(1)$. So **the supports of all the $P_I$, over all levels and arcs, overlap boundedly.**

**Lemma 2 (orthogonality on fat rectangles).** For a direction $k$ and $\sigma\ge1$ let $\Omega_{k,\sigma}(x)=(1+|x\cdot k^\perp|^2/\sigma^2+|x\cdot k|^2/R^2)^{-2}$. Let $\mathcal F$ be any family of arcs $I$, of any levels $n$, with $\angle(k,I)\le C\sigma w_n$. Then

$$
\int\Omega_{k,\sigma}(x-\cdot)\sum_{I\in\mathcal F}|P_IV|^2\le C\thinspace \sigma R\thinspace A_R(V)^2 .
$$

*Proof.* Take $x=0$ and random signs, $q=\sum\varepsilon_Ip_I$, where $p_I$ is the symbol of $P_I$. Derivatives of $p_I$ along $e^\perp$ and $e$ cost $C/(Rw_n)$ and $C/(Rw_n^2)$. With $\theta=\angle(k,e)\le C\sigma w_n$,

$$
\frac1\sigma\Big(\frac1{Rw_n}+\frac\theta{Rw_n^2}\Big)\le\frac C{Rw_n}\le C,\qquad\frac1R\Big(\frac1{Rw_n^2}+\frac1{Rw_n}\Big)\le C.
$$

By bounded overlap, $q$ has bounded derivatives in the variables dual to the $\sigma\times R$ rectangle. So $q(\mathcal D)$ is bounded on $L^2(\Omega_{k,\sigma}^{-1})$, and by duality on $L^2(\Omega_{k,\sigma})$. Average over signs, and cover the fat rectangle by $1\times R$ rectangles. ∎

**Lemma 3 (convolution).** Let $\mathsf E_Ig$ be the average of $g\ge0$ over the tile of $I$ containing the point, $\theta=\angle(k,I)$ and $\sigma=\max(1,2^n\theta)$. Then $\mathsf w_k\ast \mathsf E_Ig\le C(\sigma R)^{-1}\Omega_{k,\sigma}\ast g$.

*Proof.* A tile of length $r=2^n$ at angle $\theta\le\pi/2$ to $k$ has extent about $\sigma$ across $k$, spread uniformly, and at most $R$ along $k$. ∎

### 5.4 Proof of Theorem A

Put $L=\log(2+R)$. Let $I^+$ be the set of directions within $C_1w_n$ of $I$, with $C_1$ large enough that $J\subset I^+$ whenever $J\sim_nI$. **The key choice** is the weight

$$
M_I(T)=\frac1{|T|}\int_T\Big(D_{I^+}+\frac1LD\Big).
$$

By Cauchy–Schwarz on each tile, and then over all $(n,I,J,T)$,

$$
\sum_n\sum_{I\sim_nJ}\Big|\int Vf_I\overline{f_J}\Big|\le C\thinspace \mathrm a^{1/2}\thinspace \mathrm b^{1/2},\quad
\mathrm a=\sum_{n,I,T}M_I(T)\int_T|P_IV|^2,\quad
\mathrm b=\sum_{n,I\sim J,T}\frac{1}{M_I(T)}\int_T|f_If_J|^2 .
$$

**Factor b.** By Jensen, $M_I(T)^{-1}\le|T|^{-1}\int_T(D_{I^+}+D/L)^{-1}$. With Lemma 1 at the integration point,

$$
\mathrm b\le C\int\sum_n\sum_{I\sim_nJ}\frac{D_ID_J}{D_{I^+}+D/L}\thinspace dx .
$$

Fix $x$ and $k$. Let $a_n$ be the sum of $D_{k'}(x)$ over $k'$ at angle between $15w_n$ and $(C_0+2)w_n$ from $k$, and $S_n=\sum_{m\ge n}a_m$. Then $S_n\le CD_{I^+}(x)$ for the level-$n$ arc $I\ni k$, and $S_n\le CD(x)$. So

$$
\sum_n\frac{a_n}{D_{I^+}+D/L}\le C\sum_n\frac{S_n-S_{n+1}}{S_n+D/L}\le C\int_0^{CD}\frac{ds}{s+D/L}\le C\log(2+L).\tag{1}
$$

Multiply by $D_k$, sum over $k$ and integrate: $\mathrm b\le C\log(2+L)\lVert f\rVert_2^2$.

**Factor a.** Moving averages from $D_k$ onto $|P_IV|^2$,

$$
\mathrm a=\sum_k\int|f_k|^2\Big(\sum_{I:\thinspace k\in I^+}+\frac1L\sum_I\Big)\mathsf w_k\ast \mathsf E_I(|P_IV|^2).
$$

In the first sum $\sigma\sim1$, and Lemmas 3 and 2 give $CA_R(V)^2$. In the second, group the arcs of all levels by the dyadic size of $\sigma=\max(1,2^n\angle(k,I))$. Each group gives $CA_R(V)^2$, and there are at most $CL$ groups. The factor $1/L$ pays for them. So $\mathrm a\le CA_R(V)^2\lVert f\rVert_2^2$.

Together: $C(\log(2+L))^{1/2}A_R(V)\lVert f\rVert_2^2$. ∎

The converse uses one wave packet adapted to a rectangle that nearly attains $\kappa_R(E)$.

### 5.5 Proof of Theorem B

Do not use orthogonality across levels. The frequencies of $P_I$ have size about $s=Rw_n$, so $\lVert P_I\mathbf 1_E\rVert_{L^2(T)}\le Cr^{1/2}\omega_E(1/s)$. The bilinear bound in the proof of Lemma 1 then shows that level $n$ costs $C\omega_E(1/(Rw_n))\lVert f\rVert_2^2$. The numbers $Rw_n$ run through dyadic multiples of a constant between $K$ and $R$. ∎

### 5.6 Proof of Theorem C (time filter)

Choose a Schwartz $\chi$ with $|\chi|\ge1$ on $[0,T]$ and $\widehat\chi$ supported in $[-W,W]$, $W=W_T$. Put $f_\lambda=\int\chi(t)e^{i\lambda t}U(t)f\thinspace dt$. Its spectrum lies in $\lvert|\xi|^2-\lambda\rvert\le W$, and by Plancherel in time

$$
\int_0^T\negthinspace \negthinspace \int_E|U(t)f|^2\le\frac1{2\pi}\int\negthinspace \negthinspace \int_E|f_\lambda|^2dx\thinspace d\lambda,\qquad
\frac1{2\pi}\int\lVert f_\lambda\rVert_2^2d\lambda=\lVert\chi\rVert_2^2\lVert f\rVert_2^2 .
$$

Apply Theorem A or B to each $f_\lambda$ with $R=\sqrt\lambda$. ∎

---

## 6. Where the remaining loss is

- **Only inequality (1) loses.** It is sharp for this weight, for example when $a_n\equiv1$, so that $S_n$ grows linearly in the number of levels.
- **When it matters.** The sum in (1) is large only if, at most points of the wave's mass, the density $D_{I^+}$ grows *slowly* as $I$ widens through many levels, while staying above $D/L$. If it grows by a fixed factor per level, as for random or focusing waves, there is no loss. So the bad waves are **sparse in direction**: at a typical point, few canonical tubes are active, at widely spread angular scales.
- **Trade-off.** $M_I=D_{I^+}$ alone gives $\mathrm a\le C$, $\mathrm b\le C\log R$. The average of $D$ alone gives $\mathrm b\le C$, $\mathrm a\le C\log R$. Shell-by-shell weights $\sum_j\omega_jD_{\lbrace \text{angle}\sim2^jw_n\rbrace }$ cost $\sum_j\omega_j$ in $\mathrm a$. We found no choice that keeps both factors bounded.
- **A sufficient condition.** Let $B_n=\sum_{I\sim_nJ}f_I\overline{f_J}$ and $G=(\sum_n|B_n|^2)^{1/2}$. If for some $1<p\le2$, uniformly in $R$,

  $$
  \int G^pD^{1-p}\le D_p\lVert f\rVert_2^2 ,
  $$

then $\int_E|f|^2\le C\kappa_R(E)^{1-1/p}\lVert f\rVert_2^2$ with no loss. For $p=2$ this is a Córdoba–Fefferman inequality weighted by $1/D$. It is open. Small numerical tests (torus side up to 32, or side 24 with $R\le48$) are inconclusive: the ratio for $p=2$ stays between 1.0 and 2.5 but several test families increase slowly with $R$.
- **Only fixed $\kappa$ matters.** For $\kappa\le R^{-c}$, Carbery–Iliopoulou–Wang is already stronger than $\sqrt\kappa$.

---

## 7. What a counterexample must look like

**For Problem 2.** Suppose $S_k$ have common thickness, $\lVert f_k\rVert=1$ and $\mathcal O_T(S_k,f_k)\to0$. Then:

1. Frequencies must tend to infinity (Paper X, Lemma 4). After a time filter you may assume $\lVert(-\Delta-\lambda_k)f_k\rVert\le B$ with $\lambda_k\to\infty$.
2. Mass must escape every set of linear volume growth: for each fixed $A$, $\sup_F\mathcal O_T(F,f_k)\to0$ over sets with $|F\cap Q_r|\le Ar$ for all $r\ge1$ (Paper X, Corollary 6).
3. Mass must spread in frequency *locally*. With $R=\sqrt{\lambda_k}$ and a smooth partition $\sum_j\phi_j^2=1$ at spatial scale $R$, $\sum_j\sup_\xi\lVert\widehat{\phi_jf_k}\rVert^2_{L^2(B(\xi,1))}\to0$ (Paper X, Section 5).
4. The sets cannot contain balls of a fixed radius in every cell, or thick families of segments of a fixed length in two directions (Papers VII, IX).
5. For density $1-\kappa$ with small $\kappa$, the frequency must be at least $\exp\exp(c_T/\kappa)$, and the deleted set must be rough at many scales (Theorems B, C).

**For the strong form of Problem 1.** For fixed small $\kappa$ and $R\to\infty$, the wave must be sparse in direction at most points of its mass (Section 6), and $E$ must have an $L^2$ modulus of continuity that is not summable over dyadic scales.

---

## 8. Traps

- **The lattice analogue is false.** On $\mathbb Z^2$, the complement of the diagonal is $\gamma$-thick for every $\gamma<1$ and is not observable (Wan–Zhang, Proposition 2.3). The bad function is $(-1)^m$ on the diagonal. The corresponding energy level set of the lattice Laplacian contains straight segments. So a valid proof must use something the lattice lacks, such as curvature of the energy surface at every energy.
- **Fixed periodic sets do not test uniformity.** They are observable in the plane, but the known constants depend on the set.
- **Opposite directions.** On the full circle, pairs of nearly opposite arcs give the same difference frequency at many levels, and orthogonality across levels fails. Split into quarter-arcs first.
- **One frequency cap is not enough** (Section 4.2). Nor is *global* spreading over unit frequency balls: Paper X, Theorem 7 lifts any bad example to dimension $d+1$ with every unit ball carrying arbitrarily small mass.
- **Mizohata–Takeuchi bounds cannot be assumed.** The general conjecture is false.
- **Weights at unit scale.** The density $D$ varies at unit scale and in time. Standard Córdoba–Fefferman orthogonality needs localization at scale $R$.
- **Numerics mislead easily.** Discretizing $S$ on the same grid as the wave produces false zeros. Oversample, and recheck minimizers on a finer grid.
- **Low density is a different problem.** Every method in Section 5 is perturbative. It says nothing about thick sets with, for example, 10% of each cell.

---

## 9. Suggested attacks

These are ideas, not results.

**Problem 1**

1. **Sparse directions.** Assume the sum in (1), Section 5.4, is large. Then at most points few tubes are active, at widely separated angular scales. Such sums should behave like nearly independent terms, which makes strong concentration on a set of small density unlikely. Try to prove an exponential-square or good-$\lambda$ bound in this regime and combine it with (1) elsewhere.
2. **Go straight for the weak form.** Assume $\int_E|f|^2\ge(1-\delta)\lVert f\rVert^2$ and derive a contradiction. Near-complete concentration also holds on most tiles at most scales, which is much more rigid than a fixed fraction of mass.
3. **Use boundedness of $\mathbf 1_E$.** The proof of Theorem A uses only $L^2$ averages of $V$. For sets, $0\le V\le1$ is extra information that has not been used.
4. **Decide sharpness.** Try to build $V$ and sparse-direction waves for which $(\log\log R)^{1/2}$ is attained in Theorem A for general $V$. A general-weight counterexample would show that item 3 is essential.
5. **One-dimensional model.** Replace the circle by the parabola: $u=e^{it\partial_x^2}f$ on $0\le t\le1$, $E\subset\mathbb R\times[0,1]$ with density at most $\kappa$ in every strip $\lbrace |x-x_0-vt|\le1\rbrace$. Is $\int_E|u|^2\le\varepsilon(\kappa)\lVert f\rVert^2$ at all frequencies? The proof in Section 5 should carry over, with $\log\log$ of the frequency, but we have not written that out.

**Problem 2**

1. **Moving detectors on the line.** This is the cheapest place to look for a counterexample. A local numerical search (time 1, period at most 8, frequencies up to about 75) found lowest observed fractions of about 0.47, 0.12 and 0.02 at densities 0.8, 0.5 and 0.25, with no sign of decay to zero. It proves nothing.
2. **Many caps at once.** Paper VIII loses a power of $R$ by using one cap. Paper IX avoids the loss by summing all carriers and letting time frequency replace one spatial variable, but needs slices in $S$. Look for a version that sums over carriers and tests a merely measurable set.
3. **Density increment.** Combine a solution of Problem 1 with a scheme that raises density, for example by passing to scales or directions where $S$ is denser. No such scheme is known here.
4. **Finite matrices.** Study $m_N(T,\eta)$ for $d=2$. The only complete computation is $N=2$, $\eta=T=\frac12$, where $m_2\approx0.0472$ over all 1,296 masks (full observation would give $0.5$).

**What would count as progress**

- Any $\varepsilon(\kappa)\to0$ independent of $R$, or a proof that $\log\log$ is needed for general weights.
- $c_2(T,1-\kappa_0)>0$ for one $\kappa_0>0$ and one $T$.
- $c_2(T,\eta)>0$ for any $\eta<1$, or a sequence showing $c_2(T,\eta)=0$.
- An error in Section 5 or in the papers.

---

## 10. Links to our papers

| Paper | GitHub | Hexagon |
| --- | --- | --- |
| VII. Moving windows and intermittent observation of the free Schrödinger equation | [PDF](https://github.com/long-mathematics/aging-oscillators/blob/main/papers/VII.pdf) · [TeX](https://github.com/long-mathematics/aging-oscillators/blob/main/papers/VII.tex) · [audit](https://github.com/long-mathematics/aging-oscillators/blob/main/AUDIT-OBSERVATION.md) | [2612.07742v1](https://hexagonmath.org/2612.07742v1) |
| VIII. Polynomial wave decay for measurable thick damping | [PDF](https://github.com/long-mathematics/aging-oscillators/blob/main/papers/VIII.pdf) · [TeX](https://github.com/long-mathematics/aging-oscillators/blob/main/papers/VIII.tex) · [audit](https://github.com/long-mathematics/aging-oscillators/blob/main/AUDIT-THICK-WAVES.md) | [2612.07763v1](https://hexagonmath.org/2612.07763v1) |
| IX. Observing free Schrödinger waves through hyperplane slices | [PDF](https://github.com/long-mathematics/aging-oscillators/blob/main/papers/IX.pdf) · [TeX](https://github.com/long-mathematics/aging-oscillators/blob/main/papers/IX.tex) · [audit](https://github.com/long-mathematics/aging-oscillators/blob/main/AUDIT-SLICES.md) | Repository preprint |
| X. Schrödinger observation after deletions of linear volume growth | [PDF](https://github.com/long-mathematics/aging-oscillators/blob/main/papers/X.pdf) · [TeX](https://github.com/long-mathematics/aging-oscillators/blob/main/papers/X.tex) · [audit](https://github.com/long-mathematics/aging-oscillators/blob/main/AUDIT-DELETIONS.md) | Repository preprint |
| Working note: Planar Schrödinger observation after deletions of small density (Section 5 here) | [PDF](https://github.com/long-mathematics/aging-oscillators/blob/main/notes/density-deletion.pdf) · [TeX](https://github.com/long-mathematics/aging-oscillators/blob/main/notes/density-deletion.tex) | Not submitted |

Papers I–VI in the same repository concern aging oscillators and degenerate gradient flows and are not needed here. The author of the project papers is Christopher D. Long.
