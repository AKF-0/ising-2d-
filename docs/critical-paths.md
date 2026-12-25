# 16. Approaching the critical point along different paths

**AKF-0** · [All topics](project-overview.md#research-topics) · [Thermal derivatives](critical-fluctuations.md#05-thermal-derivatives)

On the square lattice, a temperature offset and a magnetic field both limit the growth of energy fluctuations. Which one sets the leading logarithm when they vanish together?

## Proposed leading term

Take the thermodynamic limit first. Write $p$ for the log partition function per site, $K=\beta J$, $H=\beta |h|$, $K_c=\tfrac12\log(1+\sqrt2)$ and $\delta=|K-K_c|$. Define

$$
\ell_*=(\delta+H^{8/15})^{-1}.
$$

The draft predicts that along any path to $(K_c,0)$ excluding the endpoint,

$$
\frac{p_{KK}}{\log\ell_*}\longrightarrow \frac8\pi,
\qquad
\frac{C_h}{k_B\log\ell_*}\longrightarrow \frac{8K_c^2}{\pi}.
$$

Here $p_{KK}$ measures the variance per site of the sum of nearest-neighbour spin products, each bond counted once. The formula allows an error $o(\log\ell_*)$ in that variance. A bounded error would require a stronger estimate.

| Approach | Predicted leading term of $p_{KK}$ |
|---|---|
| Zero field, either side | $\frac8\pi\log(1/\delta)$ |
| Critical isotherm | $\frac{64}{15\pi}\log(1/H)$ |
| $H=c\delta^a$ with fixed $a,c>0$ | $\frac8\pi\min(1,8a/15)\log(1/\delta)$ |

The two scales balance at $a=15/8$. The leading term there is insensitive to $c$. The proposal leaves the dependence of subleading terms on $c$ open. This scaling is consistent with the [Ising field theory analysis](https://arxiv.org/abs/hep-th/0112167) and [square-lattice scaling calculations](https://arxiv.org/abs/1002.4234).

## What is held fixed?

The derivative $p_{KK}$ holds the dimensionless field $H$ fixed. For the specific heat per site at fixed physical field $h$, both $K$ and $H$ change with inverse temperature. At each point with $H>0$,

$$
C_h/k_B=K^2p_{KK}+2KH p_{KH}+H^2p_{HH}.
$$

Concavity of magnetization in the positive field gives $0\le H^2p_{HH}\le Hp_H\le H$. The covariance matrix is positive semidefinite, so the absolute mixed term is at most $2K\sqrt{Hp_{KK}}$. Given the proposed logarithm, both corrections vanish since $\log\ell_*\le(8/15)\log(1/H)$. At zero field the thermal derivative alone suffices. The chosen path specifies where to evaluate the heat capacity. It does not prescribe a derivative along the path.

## From blocks to the infinite lattice

The argument below explains which uniform estimates the proposed joint limit requires. Put $R=\lfloor\ell_*\rfloor$. Tile the lattice by squares of side $r=\lfloor\eta R\rfloor$ at fixed small $\eta>0$. Assign the two outgoing bonds at each site to its square. Let $Y_j$ be the centered bond sum in square $j$ divided by $R\sqrt{\log R}$ and put $\Gamma_R(j)=\operatorname{Cov}(Y_0,Y_j)$.

1. The local estimate sought for every fixed $b\ge1$ is that a square of side $br$ has normalized variance tending to $(8/\pi)b^2\eta^2$. The draft starts from the zero-field energy singularity and controls the field perturbation on small squares using [near-critical FK-Ising estimates](https://arxiv.org/abs/2011.15090).
2. Expanding this variance into block pairs and dividing by $b^2$ gives

$$
\sum_{j\in\mathbb Z^2}
\prod_{i=1}^2(1-|j_i|/b)_+\,\Gamma_R(j)
\longrightarrow (8/\pi)\eta^2 .
$$

The term at zero already reaches this limit by taking $b=1$. Nonnegative bond covariances then force every fixed off-diagonal term to vanish, by choosing $b$ large enough to give it positive weight.

3. The remaining requirement is uniform control of distant blocks,

$$
\lim_{M\to\infty}\limsup_{R\to\infty}
\sum_{\|j\|_\infty>M}\Gamma_R(j)=0 .
$$

With this estimate the unweighted sum tends to $(8/\pi)\eta^2$. At positive field, translation invariance and summability identify that sum with $r^2p_{KK}/(R^2\log R)$. This yields the stated coefficient.

**Review status.** The draft uses the disagreement region of two independent spin copies to compare the distant energy terms with spin correlations. The local energy bounds under mixed boundary signs, positive association and circuit connections in that region, and the probability bound needed for the uniform tail still require independent review. Finite-graph checks of the replica identities do not control that tail.
