# The partition function per site

**AKF-0** · [All topics](project-overview.md#research-topics) · [Series](results.md) · [Worked examples](../scripts/topic_examples.py)

For the square-lattice ferromagnet take $K=\beta J\ge0$, $H=\beta|h|$ and $p=\lim_{V\to\infty}V^{-1}\log Z_V$. The quantity approximated here is $\mathcal Z=e^p=\lim_{V\to\infty} Z_V^{1/V}$. Topic 06 interpolates in the field. Topic 08 cuts off the area of certain clusters in a two-copy system.

## 06 Field interpolation

Set $t=\tanh H$, $w=1-t^2$, $F=\mathcal Z/(2e^{2K}\cosh H)$ and $A=F(K,0)$. The first two [series rows](../data/D.csv) give

$$
u=e^{-4K},\qquad m_1=(1-u^2)/2,\qquad
m_2=(1-u)^2(3+6u+5u^2)/8 .
$$

At the strong-field endpoint, $\log F=-m_1w/2-m_2w^2/4+O(w^3)$. Therefore $F(1)=1$, $F'(1)=m_1$ and $F''(1)=m_1-2m_2+m_1^2$, with derivatives in $t$.

### At the critical temperature

The [critical isotherm](https://arxiv.org/abs/1709.00582) suggests the power $t^{16/15}$. Taking $A=e^{2G/\pi}/(2+\sqrt2)$ from the [zero-field solution](https://doi.org/10.1103/PhysRev.65.117), with $G$ Catalan's constant, match the three strong-field conditions above. With rounded coefficients the resulting interpolation is

$$
\widehat F(t)\simeq 0.52475417233+0.51363412590\,t^{16/15}
-0.14475007123\,t^2+0.10636177300\,t^{32/15}.
$$

The [example script](../scripts/topic_examples.py) computes the coefficients from these conditions without a field fit.

### Across temperatures

Let $s=\sinh(2K)$ and use [Yang's spontaneous magnetization](https://doi.org/10.1103/PhysRev.85.808), $M_0=0$ for $s\le1$ and $M_0=(1-s^{-4})^{1/8}$ otherwise. Define

$$
v=1-\begin{cases}
[(1-s)/(1+s(1-s)/2)]^{15/4},&s\le1,\\
M_0^{30},&s>1,
\end{cases}
\qquad
J_a(x)=\frac12\int_0^x\frac{(1-y)^{-a}-1-ay-a(a+1)y^2/2}{y}\,dy .
$$

Our two-row approximation is

$$
\log\widehat F=-\frac{m_1 w}{2}-\frac{m_2 w^2}{4}
-M_0[J_{1/2}(w)-J_{1/2}(vw)]-C J_{7/15}(vw).
$$

Choose $C$ so that $\log\widehat F=\log A$ at $w=1$. For $K=0$ set $\widehat F=1$. Both integrals start at cubic order, preserving the two known rows. The temperature dependence also uses the exact zero-field inputs.

| Formula | Reported bound on relative error in $\mathcal Z$ | Scope of the interval calculation |
|---|---:|---|
| Critical three-power interpolation | Below 0.058% | 37 field nodes and polynomial inequalities on all 36 intervals |
| Two-row interpolation | Below 0.5% | Analytic temperature tails and 221,347 subrectangles in the intermediate region |

The bounds refer to the unrounded formulas and all real fields in the stated temperature ranges. This note summarizes the interval calculations. The example script reproduces the critical coefficients only. Errors for $Z_V$, magnetization and heat capacity require separate estimates. In particular, differentiating the interpolation in temperature can introduce an artificial singularity at nonzero field.

## 08 Disagreement clusters

Take two independent copies at the same $K,H$. On sites where they disagree, open an edge with probability $1-e^{-4K}$ if both endpoints have the same spin in the first copy. Write $m_i$ for the resulting cluster size at site $i$, with $m_i=0$ on agreement sites. The free-energy cost of requiring all clusters to have at most $M$ sites is

$$
p_V-p_{M,V}=-\frac{1}{2V}\log\Pr(\max_i m_i\le M).
$$

The [two-copy construction](results.md#8-a-two-copy-construction) bounds this loss in terms of susceptibility. An alternative works even at criticality. Close all auxiliary bonds crossing a grid of spacing $\lfloor\sqrt M\rfloor$. Every cluster now fits inside one square, which gives the field-uniform estimate

$$
0\le p-p_M\le\frac{4K}{\lfloor\sqrt M\rfloor},\qquad M\ge1 .
$$

**Proposed extension at fixed nonzero field.** Using [exponential weak mixing](https://arxiv.org/abs/1905.12928), the draft bounds the probability that many separated boxes are crossed. A large connected cluster must cross a positive fraction of such boxes. Counting the possible connected sets of boxes then gives a proposed bound $p-p_M\le C(K,H)e^{-\gamma(K,H)M}$. Its rate need not stay positive as $H\downarrow0$. Finite graph enumerations check the cutoff identities. The area-tail estimate requires the separate mixing argument.
