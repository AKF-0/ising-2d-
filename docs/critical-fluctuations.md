# Critical fluctuations on a square torus

**AKF-0** · [All topics](project-overview.md#research-topics) · [Series and notation](results.md) · [Worked examples](../scripts/topic_examples.py)

Take a periodic square of side $L$ at $K_c=\frac12\log(1+\sqrt2)$, with $K=\beta J$ and $H=\beta h$. Write $S=\sum_x\sigma_x$ and $E=\sum_{\langle xy\rangle}\sigma_x\sigma_y$, counting each bond once. The energy in zero field is $-JE$. The three questions below use different sequences of coefficients.

## 01 Energy fluctuations

The [conditional variance note](conditional-variance.md) compares fixing the total spin with fixing the order of the field expansion. The [finite-size crossover](crossover.md) explains how the choice of even order affects measurements and gives an explicit Curie–Weiss example.

How do energy fluctuations change if we give more weight to configurations with large magnetization? At zero field, set

$$
\langle f\rangle_n=\frac{\langle fS^{2n}\rangle}{\langle S^{2n}\rangle},
\qquad
V_{n,L}=\frac{\operatorname{Var}_n(E)}{L^2}-\frac8\pi\log L.
$$

With $Z_n=\sum_\sigma S^{2n}e^{KE}$, the identity $\partial_K^2\log Z_n=\operatorname{Var}_n(E)$ is exact at finite size. The subtraction removes the leading [zero-field heat singularity](https://arxiv.org/abs/cond-mat/0009054).

**Proposed asymptotic.** First take $L\to\infty$ at fixed $n$. Our calculation predicts that the finite part $V_n=\lim_{L\to\infty}V_{n,L}$ satisfies

$$
V_n=-\frac4\pi\log n+C_E+O(n^{-1}).
$$

In this order of limits, the two logarithms combine into $(8/\pi)\log(L/\sqrt n)$. Reversing the limits selects the two fully aligned configurations and drives the variance to zero.

| Weight | $V_{n,12}$ from the finite torus |
|---|---:|
| $S^4$ | −2.04596 |
| $S^8$ | −2.89776 |
| $S^{16}$ | −3.78239 |

These finite values illustrate the suppression. To obtain the coefficient analytically, the draft uses the saddle in Topic 04. Inserting two energy derivatives contributes a term proportional to $-\log z$ at scaled field $z=HL^{15/8}\asymp n^{15/16}$. Its coefficient gives $-\frac{64}{15\pi}\frac{15}{16}\log n$. One step for review is the uniform control of nearby energy insertions when integrating [mixed spin and energy correlations](https://arxiv.org/abs/2506.11324).

## 04 High moments

Let $X_L=S/L^{15/8}$ and write $\mu_{2n}=\lim_{L\to\infty}\langle X_L^{2n}\rangle$. Define $B$ by the [critical magnetization law](https://arxiv.org/abs/1709.00582) $M(K_c,H)\sim B H^{1/15}$ for $H\downarrow0$. Set $a=15B/16$, $\nu=15/8$ and $Q=2^{1/4}+1/\sqrt2$ for a square torus.

**Proposed asymptotic.** For large $n$ the draft gives

$$
\frac{\mu_{2n}}{(2n)!}
=\frac{\nu}{Q}\frac{a^{\nu n}}{\Gamma(1+\nu n)}
\left[1+O(e^{-c\sqrt n})\right],\qquad c>0 .
$$

The leading coefficients sum to $(\nu/Q)E_\nu(a^\nu z^2)$, where $E_\nu(x)=\sum_{n\ge0}x^n/\Gamma(1+\nu n)$. Replacing the first few coefficients by their actual moments restores the normalization at zero and retains the proposed large-order tail.

The argument approximates the moment generating function near the two real saddles by $Q^{-1}\exp(a z^{16/15})$ on the positive side and its reflection on the negative side. The error estimate requires control in complex sectors. A real-axis tail exponent alone cannot give this precision. Useful comparisons are the [low moments on a torus](https://arxiv.org/abs/cond-mat/9904038) and [work on the density prefactor](https://arxiv.org/abs/2508.16142).

## 05 Thermal derivatives

Here $m_n$ is a moment of the Lee–Yang zeros, distinct from the spin moment $\mu_{2n}$. In the [coefficient table](../data/D.csv) convention,

$$
u=e^{-4K},\qquad m_n(K)=2\left(\frac{1-u}{4}\right)^nD_n(u),
\qquad w=\operatorname{sech}^2H.
$$

Let $p=-\beta f$. At fixed $H$, the coefficient of $w^n$ in $p_{KK}$ is $-m_n''/(2n)$. The proposed weak-field singularity $p_{KK}(K_c,H)=C\log(1/|H|)+O(1)$ has $C=64/(15\pi)$. Since $1-w\sim H^2$, the logarithm contributes $C/(2n)$ to the coefficient. Passing from the summed singularity to the individual limit $-m_n''(K_c)\to C$ requires a remainder estimate off the real axis.

Using the [square-lattice nonlinear scaling fields](https://arxiv.org/abs/1002.4234), we combine quantities from the same row at $K_c$,

$$
R_n=-m_n''-\frac{23\sqrt2}{15}m_n'+\frac{22}{15}m_n .
$$

| $n$ | $-m_n''$ | $R_n$ |
|---:|---:|---:|
| 6 | 1.3973673750 | 1.3772036053 |
| 16 | 1.4926205047 | 1.3679964352 |
| 26 | 1.5148010115 | 1.3649955949 |

The reference value is $C=1.3581221811\ldots$. The table follows by polynomial differentiation. The predicted cancellation of the $n^{-4/15}$ and $n^{-8/15}$ terms assumes that the scaling expansion can be differentiated twice with a uniform remainder. The physical specific heat at fixed $h$ has the additional factor $K_c^2$ in its leading logarithm.

**Shared assumption.** The proposed limits in 01, 04 and 05 use the same finite-size estimate for $\log Z_{L,L}-L^2p$ on the scale $L|H|^{8/15}$. Topics 01 and 05 also need thermal derivatives. Agreement between these predictions therefore does not provide three independent tests.

Related draft arguments in the *Ising in a field* collection address the [specific-heat logarithm](https://github.com/certainpineapple/Ising-in-a-field/blob/archive-40/paper/heat/main.tex), [mixed derivatives in the scaling window](https://github.com/certainpineapple/Ising-in-a-field/blob/archive-40/paper/crossover/main.tex) and [finite-size errors](https://github.com/certainpineapple/Ising-in-a-field/blob/archive-40/paper/fisher/main.tex).
