# Finite-size crossover of exchange-energy fluctuations

**AKF-0** · [Definitions and thermodynamic limits](conditional-variance.md) · [All topics](project-overview.md#research-topics) · [Reproduce](#checks)

The exact regression ratio and the ratio of actual changes in variance can look quite different in a critical window. Rounding the expansion order matters even as the volume grows. We give a solvable example, then separate the square-lattice formulas from the scaling assumptions they require.

## The two ratios

Use $C_H$, $C_{[k]}$ and $C_{(q)}$ from the [companion note](conditional-variance.md#what-is-compared). The observable is the exchange-energy variance per site. Define
$$
 R_{\rm cond}=\frac{C_H-C_{[k]}}{C_H-C_{(q)}},\qquad
 R_{\rm lin}=1+\frac{\langle S\rangle_H}{H\operatorname{Var}_H S}.
$$
Report the changes separately wherever the denominator vanishes. Take the nearest admissible $k$ to $\langle S\rangle_H$ and the nearest even $q$ to $H\langle S\rangle_H$, with ties in $q$ rounded up.

For a scale $a_V$, let $X=S/a_V$, $z=Ha_V$, $\Phi(z)=\langle e^{zX}\rangle_0$, and $\mu=(\log\Phi)'$. At finite volume,
$$
 R_{\rm lin}=1+\frac{\mu(z)}{z\mu'(z)},\qquad
 q(z)=2\left\lfloor\frac{z\mu(z)+1}{2}\right\rfloor.
$$
The same formulas pass to a scaling limit with local convergence of the first two derivatives, away from ties. Since $\mu+z\mu'>0$ at positive $z$, the order changes at successive odd values of $z\mu$. If $\mu$ stays finite at fixed $z$, the spacing between orders survives the limit. At a tie one must specify a side or the actual limiting order.

## Curie-Weiss model

For $N$ spins take $E=S^2/(2N)$, $K=1$, $a_N=N^{3/4}$. Energy is fixed by magnetization, so $C_{[k]}=0$ exactly. The number of configurations with given $S$ is $\binom N{(N+S)/2}$. The entropy cost per spin is
$$
 I(s)=\tfrac12[(1+s)\log(1+s)+(1-s)\log(1-s)]
 =s^2/2+s^4/12+O(s^6).
$$
The quadratic term cancels the interaction. Stirling's formula gives a limiting density proportional to $\exp(zx-x^4/12)$. For $|s|\le1/2$ the rescaled summands after removing the common central factor are bounded by a constant times $\exp(|z||x|-x^4/12)$, by the positive remainder in $I$. The region $|s|>1/2$ is exponentially small. This also justifies fixed polynomial insertions and field derivatives. See [critical Curie–Weiss scaling](https://arxiv.org/abs/1509.07327) for context.

Write $\Phi(z)$ for the normalized quartic integral and $\mu=(\log\Phi)'$. Integration by parts gives $\langle X^4\rangle_z=3(1+z\mu)$, while direct integration gives the power-weighted second moment $r_q$. Since $E/\sqrt N=X^2/2$, the complete limiting functions are
$$
 \begin{aligned}
 c(z)&=\tfrac14\left[3(1+z\mu)-(\Phi''/\Phi)^2\right],\\
 r_q&=\sqrt{12}\,\Gamma((q+3)/4)/\Gamma((q+1)/4),\\
 c_q&=\tfrac14[3(q+1)-r_q^2],\\
 R_{\rm cond}(z)&=\frac{c(z)}{c(z)-c_{q(z)}}.
 \end{aligned}
$$
At the first switch $z\mu=1$ the numerical root is $z\simeq0.98655593$. The one-sided ratios are approximately **2.57279** and **11.57087**. The regression ratio is continuous there at about **2.28630**. The jump comes from the measurement rule.

At small $z$, $q=0$, $c(z)-c_0=r_0^3 z^2/4+O(z^4)$. Thus $R_{\rm cond}\sim(3-r_0^2)/(r_0^3 z^2)$, while $R_{\rm lin}\to2$. At large $z$ the maximum is at $x_*=(3z)^{1/3}$ and $x_*(X-x_*)$ tends to a standard Gaussian with converging moments. Indeed the exponent difference in this variable $y$ is $-y^2(1/2+y/(3x_*^2)+y^2/(12x_*^4))\le-y^2/6$. Hence $c(z)\to1$. The gamma ratio expansion gives $c_q\to3/4$, so both ratios tend to **4**.

| $z$ | Limiting $q$ | $R_{\rm cond}$ | $R_{\rm lin}$ | Direct $R_{\rm cond}$ at $N=65536$ |
|---:|---:|---:|---:|---:|
| 0.2 | 0 | 26.8762 | 2.0126 | 27.0728 |
| 0.8 | 0 | 3.1061 | 2.1935 | 3.1251 |
| 1 | 2 | 10.7981 | 2.2935 | 10.7072 |
| 2 | 4 | 3.9615 | 2.8843 | 3.9631 |
| 4 | 8 | 3.6121 | 3.5352 | 3.6370 |
| 8 | 22 | 3.8322 | 3.8223 | 3.8701 |
| 16 | 58 | 3.9335 | 3.9305 | 3.9891 |

## Square torus

Use $a_V=L^{15/8}$ and $Y=(E-\sqrt2 L^2)/L$. Put $W=(1,Y,Y^2-(8/\pi)\log L)$. For each $j=0,1,2$ let
$$
 F_{j,L}(z)=\langle W_j e^{z X}\rangle_0,\qquad
 f_{j,L}(k/a_V)=\tfrac12 a_V\langle W_j\mathbf1_{S=k}\rangle_0 .
$$
For triples $g$ with $g_0>0$ define $\mathcal V(g)=g_2/g_0-(g_1/g_0)^2$. The subtraction in $W_2$ cancels in differences. At finite size the exact ratio is
$$
 R_{\rm cond}=
 \frac{\mathcal V(F_L(z))-\mathcal V(f_L(k/a_V))}
 {\mathcal V(F_L(z))-\mathcal V(F_L^{(q)}(0))}.
$$
For an actual scaling curve replace $F_L$ by its locally uniform limit $F$, $k/a_V$ by $\mu(z)$ and $f_L$ by the inverse Fourier transform of $F(i t)$ componentwise. This step requires a local limit for the two energy insertions, positive density at the selected point, stable rounding and a nonzero denominator. For instance, uniform integrability of $F_{j,L}(it)$ on the expanding Fourier interval $[-\pi a_V/2,\pi a_V/2]$ together with local convergence suffices for the local limit. We do not have a closed evaluation of these three square-torus functions.

| $L$ | $H$ | $k$ | $q$ | $\Delta_S$ | $\Delta_Q$ | $R_{\rm lin}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.20 | 14 | 2 | 2.052774 | −0.034272 | 11.442840 |
| 6 | 0.10 | 32 | 4 | 2.946775 | 0.647862 | 12.122799 |
| 7 | 0.10 | 45 | 4 | 2.958410 | 0.211775 | 16.346299 |

The negative change at $L=4$ occurs even for positive $q$. At $L=7$ the actual ratio is about 13.97. Proximity of the regression ratio to 16 is insufficient evidence of convergence of the conditional ratio.

### First switch on the square lattice

At the first switch, $H\langle S\rangle_H=1$. Keep the same nearest $k$ on both sides. The two denominators are then $C_H-C_{(0)}$ and $C_H-C_{(2)}$. The transfer calculation finds opposite signs for every $L$ from 3 to 12.

| $L$ | $z$ at switch | $k$ | $C_H-C_{(0)}$ | $C_H-C_{(2)}$ | Left ratio | Right ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 1.143815 | 7 | −0.750410 | 1.139286 | −3.31429 | 2.18302 |
| 5 | 1.132937 | 19 | −0.716906 | 1.239411 | −5.06969 | 2.93244 |
| 7 | 1.129749 | 35 | −0.674200 | 1.271378 | −6.08981 | 3.22937 |
| 9 | 1.128380 | 55 | −0.642602 | 1.286393 | −6.82578 | 3.40974 |
| 12 | 1.127411 | 94 | −0.610219 | 1.297868 | −7.68055 | 3.61117 |

At these fields the zero-field exchange-energy variance exceeds the real-field value, while the $S^2$-weighted variance lies below it. The change of sign follows from switching the comparison ensemble. The data leave the sign in the infinite-volume scaling window open.

## A conditional rounding correction in two dimensions

This section assumes stronger scaling estimates than the thermodynamic argument. It predicts a test of the order selection at large $z$ **after** taking the scaling limit. Set $\kappa=16/15$, $\alpha=\kappa/2$, $r=A z^\kappa$, $\gamma=64/(15\pi)$ and $B_1=A_1^2/A$, with $A>0$. Suppose on closed sectors around the positive ray
$$
 F_0(z)\simeq Q^{-1}e^{A z^\kappa},\qquad
 F_1/F_0\simeq A_1 z^\alpha,\qquad
 \mathcal V(F(z))\simeq A_2-\gamma\log z .
$$
Here the first error is relative and the others are additive, exponentially small in $\sqrt r$ including any fixed number of scaled derivatives. Assume even symmetry and negligible contributions away from the two real coefficient saddles and away from the positive saddle on the vertical inversion line, also after the two energy insertions. More precisely, after normalization by the leading scalar integral and centering the insertions, assume tails beyond $r^{1/20}$ Gaussian widths are smaller than every inverse power of $r$. These are hypotheses, not conclusions of the finite computation.

With $\rho=q-z\mu(z)$ and $|\rho|\le1$, the predicted changes are
$$
 \begin{aligned}
 \Delta_S&=4 B_1+\frac{15\gamma/32+49 B_1/8}{r}+O(r^{-2}),\\
 \Delta_Q&=\frac{B_1}{4}+
 \frac{(\gamma/\kappa)(1/2+\rho/\kappa)+B_1/32}{r}+O(r^{-2}).
 \end{aligned}
$$
Thus the predicted upward jump of $\Delta_Q$ between adjacent even orders at a switch is $2\gamma/(\kappa^2 r)+O(r^{-2})$. If $B_1>0$, both one-sided ratios tend to 16. The leading jump in the change of variance is independent of $A_1$.

**Fixed spin.** Write the inversion variable as $zw$, with the selected magnetization $\mu(z)$. To exponential accuracy the phase is $r(w^\kappa-\kappa w)$. Use a formal source $t$ through degree two for the centered energy insertions. After factoring out the field mean and variance, the phase becomes $r g(w,t/\sqrt r)$ where
$$
 g(w,s)=w^\kappa-\kappa w+(A_1/\sqrt A)s(w^\alpha-1)
                  -(\gamma/2)s^2\log w .
$$
Let $w(s)$ solve $g_w=0$ near 1. The change in variance is minus the second $t$ derivative of the log integral. Its saddle terms are $r g(w(s),s)-\tfrac12\log g_{ww}(w(s),s)$ up to source-independent constants. The next analytic saddle coefficient is order $1/r$ before the two $t$ derivatives, hence order $1/r^2$ afterwards. This calculation uses only the local analytic model for the first two insertions. Equivalently one can expand at the original saddle with Gaussian moments as in the script. Implicit differentiation yields
$$
 -\left.\frac{d^2}{ds^2}g(w(s),s)\right|_0=4B_1,\quad
 \left.\frac12\frac{d^2}{ds^2}\log g_{ww}(w(s),s)\right|_0
 =\frac{\gamma}{2\kappa}+\frac{(\kappa-2)^2 B_1}{32(\kappa-1)^2}.
$$

**Fixed order.** Write $\lambda=q/\kappa$, $a_\lambda=\Gamma(1+\lambda)/\Gamma(1/2+\lambda)$ and $\psi=\Gamma'/\Gamma$. For a power insertion $z^\beta$ near the positive saddle, substitute $v=A z^\kappa$ in the coefficient integral, with the even reflected insertion near the negative saddle. The ratio to the scalar integral has the expansion of $A^{-\beta/\kappa}\Gamma(1+\lambda)/\Gamma(1+\lambda-\beta/\kappa)$ to all algebraic orders. This follows by comparing the two local saddle integrals to the inverse-gamma Hankel integrals through the same positive saddle. A derivative at $\beta=0$ inserts $\log z$. The mean and variance then give
$$
 \Delta_Q\simeq (\gamma/\kappa)[\psi(1+\lambda)-\log r]
               +B_1(a_\lambda^2-\lambda).
$$
Use $\lambda=r+\rho/\kappa$ up to exponentially small error, $\psi(1+\lambda)=\log\lambda+1/(2\lambda)+O(\lambda^{-2})$, and $a_\lambda^2=\lambda+1/4+1/(32\lambda)+O(\lambda^{-2})$.

## Checks

Run [the standard-library script](../scripts/check_crossover.py) from the repository root.

~~~sh
python -B scripts/check_crossover.py --jobs 4
~~~

* For $L=3$ through 7 the script computes integer multiplicities by down spins and broken bonds. Direct enumeration checks the full histograms at 3 and 4. It verifies five fields per size against the even-order generating function. Thermal weights and reported variances use floating point.
* For Curie–Weiss it compares direct binomial sums at three volumes with the limiting quartic integral and checks an integration-by-parts identity. Parentheses indicate the selected finite order.
* For the proposed square-torus correction it checks the three fixed-spin coefficients by independent rational Gaussian moment expansion. This only tests the local algebra. It cannot validate the complex-sector assumptions or the uncomputed scaling functions.

The [optional transfer check](../scripts/check_crossover_transfer.py) uses NumPy. Run `python -B scripts/check_crossover_transfer.py --jobs 4` to reproduce the first-switch data through $L=12$. It includes all cyclic momentum sectors, differentiates the row transfer matrix twice at fixed normalization and recovers the magnetization slices by a discrete Fourier transform. It compares the switch, both ratios and the regression prediction to the integer-count method through $L=7$. The standard-library script can also reach $L=9$ with `--max-side 9`.
