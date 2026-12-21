# Conditioning on magnetization or on field expansion order

**AKF-0** · [Topic 01](critical-fluctuations.md#01-energy-fluctuations) · [Finite-size crossover](crossover.md) · [Checks](../scripts/check_crossover.py)

Fixing the total spin removes one source of exchange-energy fluctuations. Selecting an even power of the total spin also changes those fluctuations. How large is the second effect relative to the first when both selections target the same positive magnetization?

For a critical square lattice our derivation gives a ratio of **16** between the two changes in the thermodynamic limit followed by the weak-field limit. The number comes from the magnetic equation of state. The main step is to relate two conditional variances to that equation. This is a research draft. Its finite checks do not establish the limit or priority.

## What is compared

Consider nearest-neighbour ferromagnetic Ising spins on a periodic hypercubic lattice with $V=L^d$ sites, $d\ge2$. Each bond enters $E=\sum_{\langle ij\rangle}\sigma_i\sigma_j$ once. Write $S=\sum_i\sigma_i$ and
$$
 P=V^{-1}\log\sum_\sigma e^{KE+HS},\qquad
 m=P_H,\quad \chi=P_{HH},\quad b=P_{KH}.
$$
Take $K=K_c$ and dimensionless field $H>0$. We measure the variance of $E$ per site. A temperature derivative taken at fixed physical field also involves the Zeeman energy.

| Symbol | Probability weight used for the variance |
|---|---|
| $C_H$ | $e^{KE+HS}$ |
| $C_{[k]}$ | $e^{KE}$ restricted to $S=k$ |
| $C_{(q)}$ | $e^{KE}S^q$ at even integer $q\ge0$, with $S^0=1$ |

Define the two changes $\Delta_S=C_H-C_{[k]}$ and $\Delta_Q=C_H-C_{(q)}$. Choose
$$
 k=Vm+O(1),\quad k\equiv V\pmod 2,\qquad q=HVm+O(1),\quad q\in2\mathbb N_0.
$$
The zero-field power weight treats the two signs of $S$ symmetrically. The matching refers to its positive saddle. The index $q$ counts powers of the field in $Z$, distinct from the row index of the high-field expansion of $\log Z$.

## An exact random order

Give $(\sigma,Q)$ joint mass $e^{KE}(HS)^q/(q! Z)$ at nonnegative even $q$. The spin marginal contains $\cosh(HS)$, so it agrees with the real-field law on every spin-flip even observable. Conditioning on $Q=q$ gives the last row of the table. Conditioning the ordinary real-field law on $S=k$ gives the middle row. The identity
$$
 \mathbb E e^{vE+tQ}=Z(K+v,He^t)/Z(K,H)
$$
determines all the entries below. Use the ordinary law for the first row and the joint law for the second.

| $T$ | $\mathbb E T/V$ | $a_T=\operatorname{Var}(T)/V$ | $b_T=\operatorname{Cov}(E,T)/V$ |
|---|---|---|---|
| $S$ | $m$ | $\chi$ | $b$ |
| $Q$ | $Hm$ | $H^2\chi+Hm$ | $Hb$ |

The variance per site explained by linear regression on $T$ is $D_T=b_T^2/a_T$. Hence, at finite volume,
$$
 D_S=\frac{b^2}{\chi},\qquad D_Q=\frac{b^2}{\chi+m/H},
 \qquad \frac{D_S}{D_Q}=1+\frac{m}{H\chi}. \tag{1}
$$
The additional $Hm$ in $a_Q$ comes from the second derivative of $He^t$. Equation (1) also holds for any even observable with nonzero covariance with $S$ under the real field, with $b$ changed accordingly.

An exact ordering holds after averaging the variance reductions over all conditioning values. The joint law makes $E$ and $Q$ conditionally independent given $|S|$. Spin reversal makes the conditional mean energy a function of $|S|$ alone. Thus
$$
 \operatorname{Var}(\mathbb E[E\mid S])\ge
 \operatorname{Var}(\mathbb E[E\mid Q]).
$$
This ordering need not hold at an individual conditioning value. Even the sign of $\Delta_Q$ can change at small sizes.

## From regression to conditional variance

**Claim for fixed field.** For each fixed $H>0$, both matched changes satisfy
$$
 \Delta_T=D_T+O_H(V^{-1}). \tag{2}
$$

Here is a direct argument for the periodic lattices above. Set $h_S(t)=H+t$, $h_Q(t)=He^t$, and put $F(t)=P(K,h_T(t))$, $G=F_K$, $J=F_{KK}$. Let $\ell$ be the selected $k$ or $q$. Write $\langle f\rangle_*$ for the ratio of two integrals over $-\pi/2\le\theta\le\pi/2$ with weight
$$
 e^{-i\ell\theta} Z(K,h_T(i\theta))/Z(K,H).
$$
Insert $f(i\theta)$ in the numerator and 1 in the denominator. The integration interval uses lattice spacing two. For $M(t)=\sqrt V[G(t)-G(0)]$, Fourier inversion with one and two energy insertions gives
$$
 -\Delta_T=\langle J-J(0)+M^2\rangle_*-\langle M\rangle_*^2. \tag{3}
$$
At a zero of $Z$, use the combined numerator before division by $Z$. It is a finite sum with energy insertions.

**Local bounds.** In the right half-plane the Lee–Yang circle theorem gives
$$
 P=dK+H-\sum_{j\ge1} c_{j,L}(K)e^{-2jH}/j,\qquad |c_{j,L}|\le1.
$$
Indeed the $c_{j,L}$ are normalized power sums of unit-modulus inverse roots. A set of $j$ down spins has even edge boundary at most $2dj$. Expanding the logarithm therefore gives polynomials of degree at most $dj$ in $e^{-4K}$. The substitution $e^{-4K}=(1+\cos x)/2$ and the trigonometric Bernstein inequality bound the first two $K$ derivatives by $C_i j^i$ near $K_c$. For $j<L$, the connected terms in the logarithm lift to the infinite lattice. Their connected supports have at most $j$ sites, too few to wrap. Rooting at a site and dividing by the number of possible roots gives the same per-site coefficient. Thus all required field derivatives converge locally exponentially in $L$ at fixed positive field, including the first two thermal derivatives.

Griffiths inequalities give $\chi\ge1-m^2$ and $b\ge2dm(1-\langle\sigma_i\sigma_j\rangle)$ by keeping the endpoint terms for each bond. A uniformly bounded local field keeps the last factor positive. Also $m\ge\tanh H$. These bounds exclude a vanishing denominator at fixed field.

**Outer arcs.** In the $S$ integral, condition on the complement of an independent set of at least $V/(2d+1)$ sites. At each such site the modulus of the conditional characteristic function is at most $\exp(-c\sin^2\theta)$. Two energy insertions affect at most four sites per term. In the $Q$ integral, taking absolute values gives the bound $Z(K,H\cos\theta)/Z(K,H)$ times a polynomial in $V$ for insertions. Monotonicity and $m\ge\tanh H$ give exponential suppression away from zero in both cases.

**Central arc.** Put $y=\sqrt{Va_T}\theta$. Since $\ell-VF'(0)$ is bounded, the phase exponent is
$$
 -y^2/2+i(c_1y+c_3y^3)/\sqrt V+O_H(y^4/V)
$$
with bounded real coefficients. Also $M=i b_T y/\sqrt{a_T}+O_H(y^2/\sqrt V)$. Truncate at $|y|=V^{1/20}$ using negative quadratic curvature on the rest of a small arc. All first corrections to the even integrands are imaginary and odd. Taylor expansion with a Gaussian majorant gives $\langle M\rangle_*=O_H(V^{-1/2})$, $\langle J-J(0)\rangle_*=O_H(V^{-1})$ and $\langle M^2\rangle_*=-D_T+O_H(V^{-1})$. This proves (2) without differentiating a local probability asymptotic.

## What extends to other dimensions

Let $m_\infty$ denote the bulk magnetization. Equations (1) and (2) imply
$$
 R(H)=\lim_{L\to\infty}\frac{\Delta_S}{\Delta_Q}
 =1+\frac{d\log H}{d\log m_\infty(H)}. \tag{4}
$$
If $m_\infty$ is regularly varying at zero with index $1/\delta>0$, then $R(H)\to1+\delta$. To see this, use concavity in positive field from the GHS inequality. The derivative lies between the two secant slopes at $(1\pm\epsilon)H$. Multiply by $H/m_\infty(H)$, pass to the limit in the secants, and then send $\epsilon$ to zero. This also accommodates slowly varying logarithmic factors.

* **Square lattice.** [Camia, Jiang and Newman, Theorem 4](https://arxiv.org/pdf/1709.00582#page=4) give $m_\infty(H)\sim B H^{1/15}$ with positive $B$. Thus the iterated limit is **16**. At fixed $L$, the regression ratio tends to **2** as $H\downarrow0$ by analyticity and spin reversal. The actual conditional ratio has no such general finite-volume limit of 2.
* **Cubic lattice.** Equation (4) still holds. The value $1+\delta_3$ requires the corresponding magnetic scaling law. A [polynomial bound in three dimensions](https://arxiv.org/pdf/2612.12311#page=3) alone does not supply it.
* **Four and higher dimensions.** There is a weaker conclusion that needs no derivative asymptotic. For $0<h<h_0$ average the actual thermodynamic ratio uniformly in $\log m_\infty$,
$$
 \frac{\int_h^{h_0} R(H)\,d\log m_\infty(H)}
 {\log[m_\infty(h_0)/m_\infty(h)]}
 =1+\frac{\log(h_0/h)}{\log[m_\infty(h_0)/m_\infty(h)]}.
$$
The [bounds recalled in Theorem 2.7](https://arxiv.org/pdf/2608.24868#page=11) put $m_\infty(h)$ between constant multiples of $h^{1/3}$ above four dimensions and allow one extra $|\log h|$ in the upper bound in four dimensions. Hence this average tends to **4** with errors $O(1/|\log h|)$ for $d>4$ and $O(\log|\log h|/|\log h|)$ for $d=4$. No pointwise conclusion follows from these bounds alone.

For a different spin system, the two local limits in (2), a nonzero mixed response and the required magnetic equation of state must all be checked. The [Curie–Weiss example](crossover.md#curie-weiss-model) derives the crossover independently.

## One sufficient joint limit in two dimensions

For the square lattice the estimate also gives a conservative joint regime $H\downarrow0$, $VH^{26/5}\to\infty$. Here are details to specify the uniformity claimed. Write $\kappa=16/15$, $u=VH^\kappa$. For $w$ in compact subsets of $\Re w>0$,
$$
 H^{-\kappa}[p(K_c,Hw)-p(K_c,0)]\longrightarrow (B/\kappa)w^\kappa
$$
where $p$ is the bulk pressure. Integrating the real magnetization law gives the positive-axis limit. The triangle inequality on $Z$ bounds the real part from above on compact sets. The value at 1 is bounded, so Borel–Carathéodory and uniqueness of analytic continuation give locally uniform convergence including derivatives. Near $w=1$, replacing $p(K_c,Hw)$ by $P(K_c,Hw)$ costs at most a polynomial in $1/H$ times $e^{-cLH}$ by the coefficient bounds above. Here $LH$ grows at least as a positive power of $V$.

Consequently $m\asymp H^{\kappa-1}$ and $\chi\asymp H^{\kappa-2}$. The endpoint bound on $b$ gives $D_T\ge cH^\kappa$. Write $t=Hz$ for $S$ and $t=z$ for $Q$. On a fixed small $z$ disk, $F(t)-F(0)=O(H^\kappa)$ and its second $z$ derivative at zero is comparable to $H^\kappa$. Summing the coefficient bounds gives $G=O(H^{-1})$, $J=O(H^{-2})$ with the same bounds on any fixed number of $z$ derivatives on a smaller disk.

On the central arc $|z|\asymp |y|/\sqrt u$. Put $W=H^{-1-\kappa/2}$. Then $\sqrt{D_T}=O(W)$ and the linear term of $M$ has error $O(W y^2/\sqrt u)$ with a real even quadratic term and remainder $O(W|y|^3/u)$. On $|y|\le u^{1/20}$ the first relative correction to the Gaussian weight is an odd imaginary polynomial divided by $\sqrt u$. The remaining error is bounded by $C(1+|y|^6)/u$. The odd terms integrate to zero. This gives errors $O(W^2/u)$ from the two terms involving $M$ in (3) and $O(H^{-2}/u)$ from $J$. Outside the small disk the independent-set bound is polynomial times $e^{-cVH^2}$, and the order integral has polynomial times $e^{-cu}$ by the real magnetization law. Both bounds beat the normalization factors. Therefore
$$
 \frac{\Delta_T}{D_T}=1+O\!\left(\frac{H^{-2-\kappa}}{uH^\kappa}\right)
 =1+O\!\left(\frac{1}{VH^{26/5}}\right).
$$
This controls the error relative to finite-volume regression. It gives no rate for the remaining convergence of the equation of state to its power law.

## Relation to existing work

[Kastner and Pleimling, Fig. 3](https://arxiv.org/pdf/0903.2341#page=3) examine microcanonical specific heat at fixed magnetization. [Weigel and Janke, Eq. (2)](https://arxiv.org/pdf/0811.3097#page=2) use thermal derivatives of log magnetization moments. Here the second derivative of $\log\langle S^q\rangle_0$ divided by $V$ gives $C_{(q)}-C_0$. The baseline used in the ratio is $C_H$. [Cancrini and Olla](https://arxiv.org/abs/1701.07705) treat fluctuation corrections for energy constraints in continuous systems.

There is a useful alternative to the random order, following the reservoir construction of [Martin-Mayor, Seoane and Yllanes, Eqs. (27)–(30)](https://arxiv.org/pdf/1107.2096#page=10). Take independent $R$ of gamma shape $q+1$ and rate $H$ under the ordinary field measure. Conditioning by density at $S-R=0$ multiplies $e^{KE+HS}$ by $S^q e^{-HS}\mathbf 1_{S>0}$ up to normalization. For positive even $q$ this gives exactly the required energy law by spin reversal. Regression on $S-R$ explains $b^2/[\chi+(q+1)/(VH^2)]$ per site. The denominator approaches $\chi+m/H$ at fixed field with matched $q$. This explains the additional variance term while keeping the finite-volume distinction between the two auxiliary variables.

The literature comparison concerns these particular observables and limits. No claim of priority is made.
