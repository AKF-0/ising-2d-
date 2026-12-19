# An Exact Series for the Free Energy of the Two-Dimensional Ising Model in a Magnetic Field

**AKF-0** · [Repository](../README.md) · [Integer coefficients](../data/D.csv) · [Examples](../results/examples.csv)

## Main result

Consider the isotropic nearest-neighbour ferromagnetic Ising model on the infinite square lattice. For $T>0$, $J\ge0$ and a uniform field $h\in\mathbb R$, set $K=\beta J$, $H=\beta|h|$ and $u=e^{-4K}$. The thermodynamic free energy per site is given by the absolutely and uniformly convergent series

$$
\boxed{
 \beta f_{\rm 2D}(K,H)=-2K-\log(2\cosh H)
 +\sum_{n=1}^{\infty}\frac{D_n(u)}{n}\,\xi^n
}
\qquad
 \xi=\frac{1-u}{4\cosh^2 H}.
$$

Each $D_n$ is an integer polynomial of degree at most $n$. A finite prescription for every order starts from the spin weights (1), takes the rectangular differences (6), transforms the resulting coefficients by (2) and (4), and divides by $(1-u)^n$ as proved in (7). This construction specifies the entire series independently of the number of rows in the accompanying table.

For example, a single reversed spin costs four disagreeing bonds, so $c_1=u^2$. Thus $C_1=1-u^2$ and $D_1=1+u$. At $J=0$ every correction vanishes, giving the independent-spin free energy.

Sections 1 and 2 establish the series and its coefficients. Section 3 uses the first $N$ coefficients to recover the pressure with a uniform error at most $1/(N+1)$. [Section 4](#4-comparison-with-the-three-dimensional-ising-model) compares the square-lattice construction with the simple cubic model of Li et al. Sections 5–8 treat magnetization, critical decay, conditional low-temperature asymptotics and alternative representations. Section 9 documents the computation.

## 1. The square lattice and its free energy

Consider nearest-neighbour ferromagnetic interactions on the square lattice. Each undirected bond contributes once. Let $\sigma_i=\pm1$, $J\ge0$ and $\beta=(k_BT)^{-1}$. Spin reversal lets us work with a nonnegative field. Write

$$
\begin{aligned}
 K&=\beta J,\quad H=\beta|h|,\quad u=e^{-4K},\quad z=e^{-2H},\\
 Z_\Lambda&=\sum_{\sigma}\exp\left(K\sum_{\langle i,j\rangle}\sigma_i\sigma_j+H\sum_i\sigma_i\right),\\
 p&=\lim_{\Lambda\uparrow\mathbb Z^2}|\Lambda|^{-1}\log Z_\Lambda=-\beta f=2K+H+\Phi(u,z).
\end{aligned}
$$

Here $p$ denotes the dimensionless pressure per site and $f$ the free energy per site. An interval $p\in[a,b]$ gives $f\in[-b/\beta,-a/\beta]$. Removing one bond changes $\log Z$ by at most $K$. Tiling large rectangles by equal boxes thus bounds the discrepancy per site by a constant times the inverse box width, plus a vanishing boundary fraction. This gives the thermodynamic limit and its independence of the boundary condition. The pressure is 1-Lipschitz in $H$.

Factor out the weight of the all-plus configuration. If $S$ is the set of minus spins, write $e(S)$ for its number of internal bonds. There are $4|S|-2e(S)$ bonds across its boundary. On a torus or in a box with fixed plus exterior spins, the normalized partition function is

$$
 \Xi_\Lambda=\sum_{S\subseteq\Lambda}u^{2|S|-e(S)}z^{|S|}.
 \tag{1}
$$

The all-plus contribution per site is $2K+H$ on a torus. The excess for a plus boundary grows only with the perimeter. We use tori to locate the zeros and plus-boundary rectangles to compute coefficients.

### 1.1. Moments of the Lee–Yang zeros

By the [Lee–Yang circle theorem](https://doi.org/10.1103/PhysRev.87.410), the zeros on a torus have the form $e^{i\theta_j}$. Assign each zero mass $1/|\Lambda|$, counting multiplicity. Expanding the logarithm in $|z|<1$ and taking the thermodynamic limit gives

$$
 \Phi=\sum_{k\ge1}c_k(u)z^k,\qquad
 M_k=\int\cos(k\theta)\,d\mu_K(\theta)=-k c_k(u).
 \tag{2}
$$

The measure $\mu_K$ is the weak limit of the empirical probability measures of zeros. Section 2 proves that every fixed coefficient stabilizes on sufficiently large tori. Real coefficients make the sine moments vanish. Density of trigonometric polynomials then gives uniqueness of the weak limit. The bound $|k c_k|\le1$ permits passage to the limit on compact subdisks. For $H>0$, the magnetization per site is

$$
 m=\partial_Hp
 =\int\frac{\sinh(2H)}{\cosh(2H)-\cos\theta}\,d\mu_K(\theta)
 =\tanh H\int\frac{d\mu_K(\theta)}{1-wx},
 \quad x=\cos^2(\theta/2),\quad w=\operatorname{sech}^2 H=\frac{4z}{(1+z)^2}.
 \tag{3}
$$

### 1.2. An exact series including zero field

Put $\eta=w/4$ and $a_n=\int x^n\,d\mu_K$. The identity $|1-ze^{i\theta}|^2=(1+z)^2(1-wx)$ and the cosine expansion of $x^n$ give

$$
\begin{aligned}
 C_n&=\tfrac{4^n}{2}a_n
 =\tfrac12\binom{2n}{n}+\sum_{k=1}^n\binom{2n}{n+k} M_k,\qquad n\ge1,\\
 p&=2K+\log(2\cosh H)-\sum_{n\ge1}\frac{C_n}{n}\eta^n.
\end{aligned}
\tag{4}
$$

The coefficient of $M_n$ is 1. The two sets of coefficients therefore determine one another order by order. Let $P_N$ be the partial sum for $p$ in (4). Following [Li et al., Lemma 5.2 and Appendix E](https://github.com/DavetheSlayer/3d-ising-formalization-evidence/blob/7684b6cec54a9375f7e52d24d1ed847e0a1ce588/Ising-Galois.pdf), set $w_n=n/(n+1)$. The function $x^n(1-w_n x)$ increases on $[0,1]$ to $1/(n+1)$. Integrating this inequality and applying (3) at $w=w_n$ with $m\le1$ yields $a_n\le(n+1)^{-1/2}$. Consequently

$$
 0\le P_N-p=\frac12\sum_{n>N}\frac{a_n w^n}{n}
 \le \frac{w^{N+1}}{\sqrt N}\le\frac1{\sqrt N}.
 \tag{5}
$$

We used $\sum_{n>N} n^{-3/2}\le2/\sqrt N$. This proves absolute and uniform convergence up to $H=0$ by continuity. In particular the value at the critical point requires no separate prescription. Substitution of (7) into (4) proves the free-energy formula stated at the start.

## 2. A finite formula at every order

Let $F_{a,b}=\log\Xi_{a,b}$ for a plus-boundary rectangle, with $F_{a,b}=0$ for nonpositive side lengths. Write $\nabla_a F_{a,b}=F_{a,b}-F_{a-1,b}$. For every $k\ge1$,

$$
 \begin{aligned}
 c_k&=[z^k]\left(F_{k,k}-2F_{k-1,k}+F_{k-1,k-1}\right)\\
 &=[z^k]\sum_{a=1}^{k}
   \left.\nabla_a^2\nabla_b F_{a,b}\right|_{b=k+1-a}.
 \end{aligned}
 \tag{6}
$$

**Proof.** Give each site its own activity. Set the activities outside the support of a monomial to zero. If the support is disconnected, the partition function factors over its components, so the monomial has zero coefficient in the logarithm. A connected support of total degree $k$ has at most $k$ sites. Adding sites along a spanning tree increases at most one span per step. Its bounding rectangle therefore satisfies $r+s\le k+1$. On a torus with both side lengths greater than $2k$, all these supports lift to the plane, and their translation classes give the per-site coefficients.

A class with bounding rectangle $r\times s$ occurs $(a-r+1)_+(b-s+1)_+$ times, with $q_+=\max(q,0)$. Taking one difference in each direction leaves each class that fits exactly once. This gives the first line of (6). Taking two differences in each direction selects classes with bounding rectangle exactly $a\times b$. Summing over $a+b\le k+1$ and telescoping in $b$ gives the second line. The largest short side needed is $\lfloor(k+1)/2\rfloor$.

### 2.1. Integrality and the degree bound

For every $n\ge1$ the quotient below is a polynomial,

$$
 D_n(u)=\frac{C_n(u)}{(1-u)^n}\in\mathbb Z[u],\qquad
 \deg D_n\le n,\qquad D_n(0)=\tfrac12\binom{2n}{n}.
 \tag{7}
$$

To prove integrality of the numerator, use $z\partial_z\log\Xi=(z\partial_z\Xi)/\Xi$ and $\Xi(u,0)=1$. Equation (6) gives $k c_k\in\mathbb Z[u]$ of degree at most $2k$. Thus $C_n$ has integer coefficients and degree at most $2n$. Every nonempty set in a finite plus-boundary box has a boundary, so $M_k(0)=0$.

To determine the multiplicity of the zero at $u=1$, fix a torus with side lengths greater than $2n$. Put $q=\tanh K$. After separating the independent-spin partition function and factors independent of the field, the only term to expand is

$$
 \log\mathbb E_{0,H}\prod_{\langle i,j\rangle}(1+q\sigma_i\sigma_j).
$$

Each contribution to the coefficient of $q^r$ is a product of expectations involving a total of $r$ edges. Each expectation is an even power of $\tanh H$, with exponent equal to the number of odd-degree vertices of its subgraph. The total exponent is at most $2r$. Since $\tanh^2 H=1-4\eta$, the degree in $\eta$ is at most $r$. The coefficient of $\eta^n$ therefore vanishes to order at least $n$ at $q=0$. This coefficient has already stabilized, and $1-u$ has a simple zero there. Division by $(1-u)^n$, whose leading coefficient is a unit in $\mathbb Z$, proves (7). At $u=1$ we use the polynomial value. The first four rows are

$$
 \begin{aligned}
 D_1&=1+u,\\
 D_2&=3+6u+5u^2,\\
 D_3&=10+30u+45u^2+31u^3,\\
 D_4&=35+140u+294u^2+364u^3+209u^4 .
 \end{aligned}
$$

In [D.csv](../data/D.csv), row $(n,j)$ gives $[u^j]D_n$. All 377 entries through order 26 are positive integers. Positivity of the individual polynomial coefficients is an observation over this finite range. Nonnegativity of the moments in (4) holds at every order.

### 2.2. Recovering a whole polynomial from one temperature

We adapt the integer extraction method of [Li et al., Appendix B](https://github.com/DavetheSlayer/3d-ising-formalization-evidence/blob/7684b6cec54a9375f7e52d24d1ed847e0a1ce588/Ising-Galois.pdf) to the square lattice. Since $a_n\le1$, we have $|D_n(u)|\le(20/3)^n/2$ for $0\le u\le2/5$. Interpolate at $2j/(5n)$ for $0\le j\le n$. The numerator of each Lagrange basis polynomial has coefficient norm at most $(7/5)^n$ in the sum of absolute values. Its denominator has magnitude $(2/(5n))^n j!(n-j)!$. Summing gives

$$
 \max_j |[u^j]D_n|\le\tfrac12(20/3)^n(7n)^n/n!
 \le\tfrac12(140\,\mathrm e/3)^n<2^{7n-1}.
$$

Take $B=2^{7N}$ and compute $B^nD_n(1/B)$ for $1\le n\le N$ in one run. Repeatedly choose the representative modulo $B$ in $[-B/2,B/2)$, subtract it and divide by $B$. The digits recover the coefficients in descending order. This works with signed coefficients at the cost of larger integers. We generate the released table by multipoint interpolation and use the single evaluation as a cross-check.

## 3. Reconstruction from the first N coefficients

**Theorem.** Given the first $N$ strong-field coefficients, put $L=N+1$ and define

$$
\begin{aligned}
 I_{k,L}(z)&=\int_0^z\frac{t^{k-1}-t^{2L-k-1}}{(1+t^L)^2}\,dt,\\
 U_L&=2K+H+\frac{\log(1+z^L)}{L}
       +\sum_{k=1}^{L-1}k c_k(u) I_{k,L}(z).
\end{aligned}
\tag{8}
$$

For every $K\ge0$ and $H\ge0$,

$$
 \boxed{0\le U_L-p\le\frac{1-\tanh(LH)}{L}
 =\frac{2z^L}{L(1+z^L)}\le\frac1L.}
 \tag{9}
$$

Hence $p=\lim_{L\to\infty}U_L$ uniformly in temperature and real field. At fixed $H>0$ the upper bound is at most $2e^{-2LH}/L$. A jump in magnetization at zero field is allowed.

**Proof.** Write $C=\cosh(2H)$ and $y=\cos\theta$ in (3). Multiply the positive kernel by the following expression involving the Chebyshev polynomial $T_L$ of the first kind,

$$
 \frac{T_L(C)-T_L(y)}{1+T_L(C)}.
$$

This factor lies in $[0,1]$. Its numerator is divisible by $C-y$, leaving a polynomial in $y$ of degree at most $L-1$ after cancellation. Write $m_L$ for the integral of the resulting kernel. Use the identity

$$
 \sinh a\,\frac{\cosh(La)-\cos(L\theta)}{\cosh a-\cos\theta}
 =\sinh(La)+2\sum_{k=1}^{L-1}\sinh((L-k)a)\cos(k\theta)
$$

Multiplying through by $\cosh a-\cos\theta$ verifies this identity by the three-term recurrences. Setting $a=2H$ and integrating gives

$$
 m_L=\frac{1-z^{2L}-2\sum_{k=1}^{L-1} k c_k(z^k-z^{2L-k})}{(1+z^L)^2}.
 \tag{10}
$$

The discarded part of the original kernel is its product with $(1+\cos(L\theta))/(1+\cosh(2LH))$. Thus

$$
 0\le m-m_L\le m\,\operatorname{sech}^2(LH)\le\operatorname{sech}^2(LH).
 \tag{11}
$$

Since $\Phi(u,0)=0$ at infinite field,

$$
 p=2K+H+\int_H^\infty(1-m(K,s))\,ds .
$$

Replace $m$ by $m_L$ and set $t=e^{-2s}$ to obtain (8). Integrating (11) gives (9). Continuity of the pressure extends the result to $H=0$ without a differentiability assumption.

### 3.1. Using the exact zero-field value

The error $E_L(H)=U_L(K,H)-p(K,H)$ is nonincreasing in $H$. It follows that

$$
 E_L(H)\le\min\left\{\frac{1-\tanh(LH)}L,\;U_L(K,0)-p(K,0)\right\}.
$$

[Onsager's zero-field solution](https://doi.org/10.1103/PhysRev.65.117) can be written for $s=\sinh(2K)>0$ as

$$
 p(K,0)=\tfrac12\log(2s)+\frac1{2\pi}\int_0^\pi
 \operatorname{arcosh}(s+s^{-1}-\cos q)\,dq .
 \tag{12}
$$

At $K=0$, $p(0,0)=\log2$. For independent spins all $C_n$ vanish and the moment series is exact at every truncation. The published intervals use only (5) and (9), so they do not require numerical integration of (12).

### 3.2. A monotone sequence of upper bounds

Define the Fejér polynomial $S_L(y)=(1-T_L(y))/(1-y)$, with $S_L(1)=L^2$. Then $0\le S_L(y)\le L^2\le S_L(C)$. Multiply the kernel in (3) by $1-S_L(y)/S_L(C)$. Denote the resulting integral by $\widetilde m_L$ and the corresponding pressure approximation by $\widetilde U_L$. Expanding $S_L=L+2\sum_{k=1}^{L-1}(L-k)T_k$ gives

$$
 \widetilde m_L=
 \frac{\sum_{k=1}^{L-1}(L-k)(1+z^k)^2z^{L-1-k}m_k}
 {(1+z+\cdots+z^{L-1})^2}.
$$

Since $S_{2L}=2(1+T_L)S_L$, doubling the index multiplies the error kernel by a factor between zero and $\operatorname{sech}^2(LH)$. Thus $p\le\widetilde U_{2L}\le\widetilde U_L$ and $\widetilde U_{2L}-p\le(1-\tanh(LH))/L$. Starting at $\widetilde m_2=\tanh H$ gives a series of nonnegative corrections,

$$
 p=2K+\log(2\cosh H)-\sum_{j\ge1}(\widetilde U_{2^j}-\widetilde U_{2^{j+1}}).
$$

## 4. Comparison with the three-dimensional Ising model

Our calculation concerns the **two-dimensional square lattice**. Jinzheng Li, Yuqi Li, Yidi Qi and Hao-Yu Sun study the **three-dimensional simple cubic lattice** in [*An exact solution to the three-dimensional Ising model: the arithmetic construction*](https://github.com/DavetheSlayer/3d-ising-formalization-evidence/blob/7684b6cec54a9375f7e52d24d1ed847e0a1ce588/Ising-Galois.pdf). Their introduction defines an exact series solution through convergence and a finite local-weight formula for every coefficient. We use that criterion to compare the two constructions.

### 4.1. The two free energies

Use $K,H,u$ as in Section 1, with $w=\operatorname{sech}^2 H$ and $\xi=(1-u)w/4$. Their variables $y$ and reduced field $h$ correspond to our $u$ and $H$. Converting their pressure in equation (1.1) to reduced free energy gives

$$
\begin{aligned}
 \beta f_{\rm 2D}&=-2K-\log(2\cosh H)+\sum_{n\ge1}D_n(u)\,\xi^n/n,\\
 \beta f_{\rm 3D}&=-3K-\log(2\cosh H)+\sum_{n\ge1}\mathrm{Pal}_n(u)\,\xi^n/n .
\end{aligned}
$$

The coupling terms count bonds per site. Reversing one spin breaks four bonds in the plane and six on the cubic lattice. Consequently $D_1=1+u$ while $\mathrm{Pal}_1=1+u+u^2$. The lattice dependence is already present at first order.

| Shared question | This work · 2D | Li et al. · 3D |
|---|---|---|
| Lattice and observable | Square lattice, free energy per site $f_{\rm 2D}$ | Simple cubic lattice, pressure per site $\psi_{\rm 3D}=-\beta f_{\rm 3D}$ |
| Domain | All positive temperatures and real uniform fields, including zero field and criticality | Same domain for the cubic lattice |
| Coupling term in $-\beta f$ | $2K$ | $3K$ |
| Coefficient at order $n$ in the correction to $\beta f$ | $D_n(u)/n$, with $D_n\in\mathbb Z[u]$ of degree at most $n$ | $\mathrm{Pal}_n(u)/n$, with $\mathrm{Pal}_n\in\mathbb Z[u]$ of degree at most $2n$ |
| Finite extraction from local weights | Connected supports and rectangle differences | Kummer trace and cyclic norm |
| Moment representation | Moments of $\cos^2(\theta/2)$ from square-lattice Lee–Yang zeros | Same function of the cubic-lattice zeros |
| Error in $\beta f$ after $N$ terms of the moment series | At most $w^{N+1}/\sqrt N$ | At most $w^{N+1}/\sqrt N$ |
| Ordered-phase zero-field moment tail | Leading term $m_{0,\rm 2D}/\sqrt{\pi N}$ | Leading term $m_{0,\rm 3D}/\sqrt{\pi N}$ |
| Susceptibility above the critical temperature | Sum of the normalized moments, including order zero | Same identity with cubic-lattice moments |

For the cubic lattice see equations (1.1)–(1.6), (1.8), Section 5 and the discussion of susceptibility in the introduction. The square-lattice entries follow from (1)–(7) and Section 5. The spontaneous magnetization and the critical coupling in each column belong to that lattice.

### 4.2. What changes with the truncation

Both moment truncations have the same stated bound at equal $N$ and $H$. In two dimensions the invertible triangular transform (4) also lets us use precisely those $N$ inputs in (8). The resulting **different approximant** has error at most $(1-\tanh((N+1)H))/(N+1)$ in reduced free energy. The improvement in the uniform guarantee comes from the choice of approximation. It gives no ordering of the physical free energies or the computational difficulty of the two models.

For instance at $u=1/2$, $z=1$ and $N=26$, the moment interval for $p_{\rm 2D}$ is $[0.52811598479701,0.72423211993521]$ and the Chebyshev interval is $[0.68811093126570,0.72514796830274]$. Taking the intersection uses the Chebyshev lower endpoint and the moment upper endpoint. A narrower guaranteed interval need not improve both endpoints.

### 4.3. A same-lattice check by decoupling planes

A separate consistency check uses Appendix E of the [same manuscript](https://github.com/DavetheSlayer/3d-ising-formalization-evidence/blob/7684b6cec54a9375f7e52d24d1ed847e0a1ce588/Ising-Galois.pdf), equations (E.4)–(E.13). Start with three independent directional couplings. Set $K_3=0$, hence $y_3=1$, before imposing $y_1=y_2=u$. The planes then decouple. Their coefficients before division by the temperature factor obey

$$
 C_n^{(3)}(u,u,1)=C_n^{(2)}(u,u)=C_n(u)=(1-u)^nD_n(u).
$$

The single-site ratio in (E.4) gives $G_k^{(2)}=-kc_k=M_k$, so (E.6) becomes (4) term by term. The decoupling identity uses the anisotropic polynomial. Knowing only its isotropic diagonal $C_n^{(3)}(u,u,u)$ does not determine its value at $(u,u,1)$. At zero field (E.14)–(E.16) recover the square-lattice free energy used in (12).

## 5. Spontaneous magnetization and the residual measure

Let $\ell$ be uniform probability measure on the unit circle and $m_0=m(K,0^+)$. [Yang's formula](https://doi.org/10.1103/PhysRev.85.808) for the square lattice gives

$$
 K_c=\tfrac12\log(1+\sqrt2),\qquad
 m_0=\begin{cases}
 0 & K\le K_c,\\
 (1-\sinh^{-4}(2K))^{1/8} & K>K_c .
 \end{cases}
$$

We will show that $\mu_K-m_0\ell$ is a positive measure. Removing this known uniform component preserves the moment inequalities and isolates the contribution of spontaneous magnetization.

### 5.1. Local ratios at fixed moduli

On a finite ferromagnetic graph, allow a different activity at each site and weight every disagreeing bond by $e^{-2K_e}$. Write $\Xi=P_i^++z_iP_i^-$ and $R_i=P_i^-/P_i^+$. If $|z_j|\le r_j\le1$ for every $j\ne i$, then

$$
 |R_i(\boldsymbol z)|\le R_i(\boldsymbol r).
 \tag{13}
$$

**Proof.** Remove zero-coupling edges and cancel factors from components disjoint from $i$. First consider a connected graph with all variables in the closed disk and at least one, say $z_i$, strictly inside. We prove nonvanishing by induction on the number of vertices. Fixing spin $i$ to plus shrinks every neighbouring activity. Each remaining component contains one of these neighbours, so $P_i^+\ne0$ by induction. With all other variables in the open disk, the multivariate Lee–Yang theorem gives $|R_i|\le1$. Continuity extends this to the closed disk, hence $1+z_iR_i\ne0$. The one-site case is immediate. Ratios with cancelled factors are interpreted by continuity.

Now prove (13) by induction on the number of vertices and, for a fixed graph size, on the number of radii less than one. When all radii are one, spin reversal gives $R_i(\boldsymbol1)=1$. Choose $j\ne i$ with radius $s<1$. Keeping all other complex variables fixed, write

$$
 R_i=A+\frac{V z_j}{1+D z_j}.
$$

Denote the parameters evaluated at the remaining real radii by $A_0,V_0,D_0$. Here $D$ is the ratio at $j$ with spin $i$ fixed to plus, including any direct bond factor. Induction on the smaller graph gives $|D|\le D_0<1$. The strict inequality follows from a path of positive couplings from the pinned spin to $j$. In the expansion in factors $1+\tanh K_e\,\sigma_i\sigma_j$, this path contributes a positive term to the magnetization numerator. Other spins pinned by zero activities can be treated by starting at the last pinned site on the path.

The maximum projection of the image of $|z_j|\le s$ onto a unit direction $\omega$ is

$$
 \operatorname{Re}(\bar\omega A)+
 \frac{|V|s-\operatorname{Re}(\bar\omega V\bar D)s^2}{1-|D|^2s^2}.
$$

The second term is a nonnegative linear combination of $s/(1-|D|s)$ and $s/(1+|D|s)$. In the variable $b=s/(1+D_0s)$ these functions become $b/(1-(D_0\pm|D|)b)$, both convex. The supremum over directions remains convex, whereas $A_0+V_0b$ is affine. It suffices to compare the endpoints $s=0,1$. The former pins and removes site $j$. The latter reduces the number of strict radii by one. The two inductions give the endpoint comparisons.

On a torus with uniform $z=re^{i\alpha}$, the local magnetization is $(1-zR_i)/(1+zR_i)$. By (13) its real part lies between the positive real-field magnetization at $H=-\tfrac12\log r$ and its reciprocal. The bounds pass to the thermodynamic limit. This real part is the Poisson integral of $\mu_K$. Integrate against a nonnegative continuous test function in $\alpha$ and let $r\uparrow1$. This yields

$$
 \mu_K\ge m_0\ell,\qquad
 m_0\ell\le\mu_K\le m_0^{-1}\ell\quad(K>K_c).
 \tag{14}
$$

### 5.2. Residual moments and susceptibility

Set $s=|\sin(\theta/2)|$ and let $\nu$ be the pushforward of $\mu_K-m_0\ell$ under this map. Put $\tau=\tanh H$. The uniform component contributes the constant $m_0$ to the magnetization and zero to $\Phi$. Therefore

$$
 \begin{aligned}
 A_0&=1-m_0,\qquad
 A_j=\int (1-s^2)^j\,d\nu(s)
 =\frac{2(1-u)^jD_j(u)-m_0\binom{2j}{j}}{4^j},\quad j\ge1,\\
 m&=m_0+\tau\sum_{j\ge0} A_j w^j,\qquad
 \Phi=(1-m_0)\log(1+z)-\tfrac12\sum_{j\ge1} A_j w^j/j .
 \end{aligned}
 \tag{15}
$$

The magnetization identity holds first for $H>0$. All alternating differences of $A_j$ are nonnegative, since replacing $A_j$ by $A_j-A_{j+1}$ multiplies the integrand by $s^2$. Monotone convergence gives

$$
 \chi_+=\lim_{H\downarrow0}\frac{m-m_0}{H}
 =\sum_{j\ge0} A_j=\int s^{-2}\,d\nu(s).
 \tag{16}
$$

This identity allows an infinite value. Below the critical temperature it gives the response of the plus phase as the field tends to zero from above. If $\chi_+<\infty$, (15) gives $m-m_0\le\chi_+H$. Integrating the uniform part of the error in (11) exactly and bounding the residual part gives

$$
 0\le U_L-p-m_0\frac{\log(1+z^L)}L
 \le \frac{\chi_+\log 2}{L^2}.
 \tag{17}
$$

Without assuming finite susceptibility we can bound the error directly by $\int_H^\infty(m(K,h)-m_0)\operatorname{sech}^2(Lh)\,dh$ in place of the displayed estimate. At fixed $K$, setting $t=Lh$ and using dominated convergence gives $o(L^{-1})$ uniformly in $H$. In particular

$$
 m_0=\lim_{L\to\infty}\frac{L}{\log2}\big[U_L(K,0)-p(K,0)\big].
$$

For the moment truncation, the argument of Section 1.2 applied to $\nu$ gives $A_n\le (m(K,H_n)-m_0)/\sqrt{n+1}$ where $\tanh H_n=1/\sqrt{n+1}$. The residual moments are therefore $o(n^{-1/2})$ at fixed $K$. Since the uniform component contributes $m_0\binom{2n}{n}/4^n$, Stirling's formula and summation imply

$
 \lim_{N\to\infty}\sqrt{\pi N}\,[P_N(K,0)-p(K,0)]=m_0 .
$

This identity does not require the stronger hypothesis of Section 6.

### 5.3. Critical decay

[Camia, Garban and Newman](https://arxiv.org/abs/1205.6612) established $m(K_c,H)\asymp H^{1/15}$ as $H\downarrow0$, where $\asymp$ denotes bounds above and below by positive constant multiples. Integrating (11) gives $U_L-p=O(L^{-16/15})$ uniformly in real field at $K_c$.

At criticality $a_n\asymp n^{-8/15}$. Indeed, take $\tau=r$. The kernel in (3) becomes $r/[r^2+(1-r^2)s^2]$. For $s\le r$ it is at least $1/(2r)$, giving $\nu([0,r])\le C r^{16/15}$. On $s>Ar$ the contribution is at most $C'r^{1/15}A^{-14/15}$ by summation over dyadic intervals. For sufficiently large fixed $A$, the remaining interval contributes at least half the magnetization. The kernel is at most $1/r$, so $\nu([0,Ar])\ge c'r^{16/15}$. Restrict the moment integral to $s\le n^{-1/2}$ for the lower bound. For the upper bound use $(1-s^2)^n\le e^{-ns^2}$ on dyadic intervals. Summation gives the actual zero-field tail at criticality,

$$
 P_N(K_c,0)-p(K_c,0)=\Theta(N^{-8/15}).
$$

This two-sided order applies to the moment truncation. The Chebyshev bound comes from integrating the magnetization error.

## 6. Low-temperature asymptotics under a one-sided expansion

Fix $K>K_c$. Throughout this section assume the following one-sided expansion as $H\downarrow0$,

$$
 m(K,H)=m_0+\chi_+ H-c H^2+o(H^2),\quad 0<\chi_+<\infty,\quad c>0 .
 \tag{18}
$$

We derive the consequences of (18) below. Formula (9) and the tabulated intervals hold independently of this assumption.

### 6.1. Tail after subtracting the uniform component

Push $s^{-2}d\nu$ forward under $y=s^2/(1-s^2)$ to obtain $\gamma$. By (14) there are no endpoint atoms at this temperature. Equations (15) and (16) imply

$$
 \int\frac{\tau^2}{y+\tau^2}d\gamma(y)=
 \chi_+-\frac{m(K,\operatorname{arctanh}\tau)-m_0}{\tau}
 =c\tau+o(\tau).
$$

For $\gamma_\epsilon(E)=\epsilon^{-1/2}\gamma(\epsilon E)$ take $\tau^2=\epsilon t$. Then $\int(y+t)^{-1}d\gamma_\epsilon\to c/\sqrt t$. The limiting measure is $c\,dy/(\pi\sqrt y)$. To see uniqueness, weight by $1/(1+y)$ and push forward to $r=1/(1+y)\in[0,1]$. The total masses stay bounded and every subsequential limit has the same integrals of $1/(1+(t-1)r)$. Expansion around $t=1$ gives all moments and therefore uniqueness. It follows that $\gamma([0,Y])\sim2c\sqrt Y/\pi$.

Restoring the factor $s^2$ and integrating by parts gives $\nu([0,s])\sim2cs^3/(3\pi)$. Setting $v=js^2$ in the moment integral and using an exponential majorant gives

$$
 A_j\sim\frac{c}{2\sqrt\pi}j^{-3/2},\qquad
 \sup_{H\ge0}(\Phi_N^{\rm rem}-\Phi)
 =\tfrac12\sum_{j>N}A_j/j\sim\frac{c}{6\sqrt\pi}N^{-3/2}.
 \tag{19}
$$

Here $\Phi_N^{\rm rem}$ denotes the truncation of (15). The maximum occurs at zero field. The uniform component has moments $\binom{2j}{j}/4^j\sim1/\sqrt{\pi j}$, giving the leading term $m_0/\sqrt{\pi N}$ in the uncorrected zero-field tail of (4).

### 6.2. Hermite interpolation and a zero-field correction

Put $D=2n+1$, $x=1-s^2$ and $f_H(x)=-\log(1-wx)$. Interpolate the values and first derivatives of $f_H$ at $x_j=\cos^2(j\pi/D)$, $1\le j\le n$. The resulting polynomial $P_H$ has degree at most $2n-1$. Define

$$
 \Phi_n^{\rm I}=(1-m_0)\log(1+z)-\tfrac12\int P_H(x)\,d\nu(s),\qquad
 E_D(H)=2(\Phi_n^{\rm I}-\Phi).
$$

Only $A_0,\ldots,A_{2n-1}$ are needed. Write $q(x)=U_{2n}^{\rm Cheb}(\sqrt x)/D$, with $U^{\rm Cheb}$ the Chebyshev polynomial of the second kind. Its zeros are the interpolation nodes. The Hermite remainder for $1/(y-x)$ is $q(x)^2/[q(y)^2(y-x)]$. Subtracting this expression cancels the pole at $x=y$, and the remainder has a double zero at each node. Using $f_H(x)=\int_{\cosh^2 H}^\infty[(y-x)^{-1}-y^{-1}]\,dy$ gives

$$
 E_D(H)=\int_H^\infty\frac{\sinh(2h)}{q(\cosh^2h)^2}
  \int\frac{q(1-s^2)^2}{\sinh^2h+s^2}\,d\nu(s)\,dh.
 \tag{20}
$$

Thus $0\le E_D(H)\le E_D(0)$. Equation (12) determines $E_D(0)$, giving a two-sided enclosure at any real field. This step uses positivity of the residual measure alone.

Under (18) one can refine this estimate. Put $t=Dh,\ v=Ds$ and use $q(1-s^2)=\sin(D\arcsin s)/(Ds)$ and $q(\cosh^2h)=\sinh(Dh)/(D\sinh h)$. The measures $D^3\nu(dv/D)$ converge on bounded intervals to $(2c/\pi)v^2dv$. The scaled integral kernel tends to

$$
 \frac{2t^3}{\sinh^2t}\frac{\sin^2v}{v^2(t^2+v^2)}.
$$

To justify the limit, the first factor before passage to the limit is bounded by $Ct$ for $t\le1$ and by $Ct^3e^{-2t/3}$ for $t\ge1$. The remaining factors are bounded by $C\min(1,v^{-2})/(t^2+v^2)$. After integration in $t$ the bound is $O(1+|\log v|)$ at $v<1$ and $O(v^{-4})$ at $v\ge1$. Together with $D^3\nu([0,v/D])\le Cv^3$, dyadic summation controls both tails uniformly. Using $\int_0^\infty\sin^2v/(t^2+v^2)\,dv=\pi(1-e^{-2t})/(4t)$ yields

$$
 J(\lambda)=4\int_\lambda^\infty\frac{t^2}{e^{2t}-1}\,dt,\qquad
 \sup_{H\ge0}|D^3 E_D(H)-cJ(DH)|\longrightarrow0 .
$$

Monotonicity of tail integrals in their lower endpoint and continuity of the limiting function give uniform convergence. Since $J(0)=\zeta(3)$, we can eliminate the unknown $c$,

$$
 \Phi_n^{\rm corr}(H)=\Phi_n^{\rm I}(H)-
 \frac{J(DH)}{\zeta(3)}[\Phi_n^{\rm I}(0)-\Phi(0)],\qquad
 \sup_{H\ge0}|\Phi_n^{\rm corr}-\Phi|=o(D^{-3}).
$$

This last estimate is asymptotic. The positive remainder in (20) gives finite-order bounds.

## 7. Differential relations and an operator representation

Section 7.1 concerns a bivariate formal series. Section 7.2 shows which scalar a solution of the stated operator equation determines. Neither result enters the numerical intervals.

### 7.1. A restriction on mixed differential relations

Write $\mathcal U=u\partial_u$ and $\mathcal Z=z\partial_z$. We give an argument for algebraic independence of $\{\mathcal U^a\mathcal Z^b\Phi:(a,b)\in E\}$ over $\mathbb C(u,z)$ for every finite set $E$ of nonnegative integer pairs, including sets containing $(0,0)$.

**Coefficients near maximal area.** Write $\Phi=\sum_{p\ge2}u^p F_p(z)$, using $p$ locally for the half-perimeter index. A component occupying $r$ columns and $s$ rows has half-perimeter at least $r+s$ and area at most $rs$. Counting components with multiplicity in the logarithm gives $\deg F_p\le\lfloor p^2/4\rfloor$. The connected-support argument of Section 2 ensures a finite sum for every coefficient.

For each fixed $d\ge0$ and all sufficiently large $n$,

$$
 [z^{n^2-d}]F_{2n}(z)=[w^d]A(w),\qquad
 A(w)=\left(\sum_{j\in\mathbb Z}w^{j^2}\right)\prod_{\ell\ge1}(1-w^\ell)^{-4}.
 \tag{21}
$$

Two or more components give area at most $(n-1)^2+1$. A gap in a row or column forces the sum of the bounding side lengths to be at most $2n-1$, limiting the area to $n^2-n$. Only the linear term of the logarithm contributes, and the box has size $(n+j)\times(n-j)$. There are $d-j^2$ missing cells. Once this number is smaller than either side, a full row and a full column exist. With these as axes, row and column convexity forces the missing cells in each quadrant to form a partition at its outer corner. For fixed deficit and sufficiently large boxes these four partitions are disjoint, giving (21).

**Linearization.** Suppose a nonzero polynomial relation $P(u,z,\{Y_{ab}\})$ holds. Clear denominators and choose a relation of minimal total degree in the $Y$ variables. Substitute the actual derivatives into $\partial P/\partial Y_{ab}$ to obtain $Q_{ab}$. At least one is nonzero by minimality. Put $\nu=\min\operatorname{ord}_u Q_{ab}$ and $B_{ab}=[u^\nu]Q_{ab}$. Let $\Phi_{<p}$ be the truncation through order $p-1$. Expand the relation there. For $p>\nu$, products of two tails have order greater than $p+\nu$, so

$$
 \sum_{a,b}B_{ab}(z)p^a\mathcal Z^b F_p(z)=
 -[u^{p+\nu}]P\big(u,z,\{\mathcal U^a\mathcal Z^b\Phi_{<p}\}\big).
$$

Each index on the right is at most $p-1$, and their sum is at most $p+\nu$. By convexity of the square, the degree in $z$ is at most $O(1)+((p-1)^2+(\nu+1)^2)/4$. Set $p=2n$ and $z=1/w$ and multiply by $w^{n^2}$. Each fixed Laurent coefficient on the right eventually vanishes. Equation (21) makes each corresponding coefficient on the left a polynomial in $n$ for all sufficiently large integers. It must vanish identically, so

$$
 \sum_{a,b}B_{ab}(w^{-1})(2n)^a(n^2-w\partial_w)^b A(w)=0 .
$$

For the largest $b$ present, the leading derivative coefficient is $(-1)^b\sum_a B_{ab}(w^{-1})(2n)^a$, a nonzero polynomial in $n$. A suitable fixed $n$ gives a nonzero linear ordinary differential equation for $A$ with rational coefficients.

**Singularities.** Let $\zeta$ be a primitive root of unity of odd order $l$ and put $w=\zeta e^{-t}$. Grouping the Gaussian Riemann sum by residue classes modulo $l$ gives

$$
 \sqrt t\sum_j w^{j^2}\longrightarrow
 \frac{\sqrt\pi}{l}\sum_{r=0}^{l-1}\zeta^{r^2}.
$$

The finite sum has squared modulus $l$, since $(r,s)\mapsto(r-s,r+s)$ is invertible modulo odd $l$. Expand the logarithm of the product and use $t|w|^k/[k(1-|w|^k)]\le1/k^2$ to pass to the limit termwise. Then

$$
 t\log\left|\prod_{j\ge1}(1-w^j)^{-4}\right|
 \longrightarrow 4\sum_{l\mid k} k^{-2}>0.
$$

Thus $A$ diverges radially at infinitely many roots of unity. A linear differential equation with rational coefficients has only finitely many singular points, and its solutions extend analytically across ordinary points. This is a contradiction.

For a fixed transcendental value of either parameter the same argument rules out algebraic ordinary differential relations in the other variable. Indeed, after clearing denominators a relation would make finitely many coefficient columns linearly dependent. All corresponding maximal minors are rational-coefficient polynomials in the fixed parameter. Vanishing at a transcendental value forces each minor to vanish identically, producing a bivariate relation. This specialization argument leaves algebraic parameters open and allows integral and shift equations.

### 7.2. The scalar determined by a single kernel

Let $0<u<1$, $v=u^2z$, $c_*=\sqrt{u^{-1}-1}$, $\ell_s=(1,c_*s)^{\mathsf T}$ and $a_s=v^{s/4}\ell_s$ for $s=0,1$. On the real Hilbert space $\mathcal H=L^2[0,1]$, identify the subspaces supported on the two half intervals with copies of a common space. For a nonzero Hilbert–Schmidt kernel $A$ define

$$
 J_*=\begin{pmatrix}0&0\\I&c_* I\end{pmatrix},\quad
 L_0=A,\quad L_1=A J_*,\qquad R=\binom{L_0}{L_1},
 \quad W=(R^*R)^{1/2},\quad Y=(RR^*)^{1/2}.
$$

Write $L(s)=\sum_i a_{s,i}L_i$. Consider the equation

$$
 \sum_{s=0}^1 a_sa_s^*\otimes L(s)^2=t(I_2\otimes W)Y,\qquad
 t=\frac{\sum_s\operatorname{Tr}L(s)^4}{\operatorname{Tr}W^4}>0 .
 \tag{22}
$$

If (22) has a solution, every solution gives $p=2K+H+\log t$. The uniqueness assertion concerns the scalar $t$.

**Proof.** Normalize $\operatorname{Tr}W^4=1$, write $\mathcal E$ for the left side of (22) minus its right side, and stack $L_i^*$ vertically to form $\bar R$. The identity $YR=RW$ and cyclicity of the trace give

$$
 0=\operatorname{Tr}\bar R^*\mathcal E R
 =\tfrac t2\sum_i\|L_iW-WL_i^*\|_{\rm HS}^2.
$$

Hence $\sum_i L_iW^2L_i^*=W^4$ and $(L_iL_i^*)^2\preceq L_iW^2L_i^*\preceq W^4$. Monotonicity of the positive square root yields $L_iL_i^*\preceq W^2$. Remove the common nullspace $\ker W$. Now $W$ is injective with dense range. The map $Wx\mapsto L_i^*x$ is a contraction. Extending it and taking the adjoint gives $L_i=WB_i$, where $L_iW=WL_i^*$ ensures $B_i=B_i^*$.

The polar decomposition $R=UW$ gives an isometry $U$ with blocks $U_i$. Write $B(s)=\sum_i a_{s,i}B_i$. Cancelling the left factor $I_2\otimes W$ gives

$$
 M=\sum_s a_sa_s^*\otimes B(s)WB(s)=tUWU^*,\qquad
 F_i(B)=\sum_s a_{s,i}a_sa_s^*\otimes B(s).
$$

Direct multiplication yields $F_i(B)UW=M(e_i\otimes I)=tUB_iW$. For $y\in\ker M=\ker U^*$, each $B(s)(a_s^*\otimes I)y$ vanishes. Thus $F_i(B)y=0$ there and $F_i(B)=tUB_iU^*$.

After $m$ iterations of this transformation on the pair of operators, the zeroth block has norm $t^m\|B_0\|$. Expanding the sums with $\ell_s^*\ell_r=u^{-sr}$ gives the terms of the following row transfer matrix, each tensored with the endpoint factor $B_0+c_*s_m B_1$,

$$
 \mathcal T_m=\sum_{s_1,\ldots,s_m}v^{\sum_j s_j}
 u^{-\sum_{j<m}s_js_{j+1}}\bigotimes_j\ell_{s_j}\ell_{s_j}^*,
 \qquad \Lambda_m=\|\mathcal T_m\|.
$$

Since $L_0=A\ne0$, we have $B_0\ne0$. Projecting the last spin factor onto the unit vector $(\sqrt{1-u},-\sqrt u)$ keeps only $s_m=0$. Bounding the self-adjoint endpoint by its norm on the other side gives

$$
 (1-u)\Lambda_{m-1}\|B_0\|\le t^m\|B_0\|
 \le\Lambda_m\max_s\|B_0+c_*s B_1\|.
$$

Taking the height to infinity at fixed width makes $\log\Lambda_m$ the logarithm of the normalized strip partition function per row. Joining strips adds one horizontal bond per row, so $\Lambda_j\Lambda_m\le\Lambda_{j+m}\le u^{-1}\Lambda_j\Lambda_m$. Thus $\Lambda_m^{1/m}\to e^\Phi$. Taking $m$th roots proves the claim conditional on existence of a kernel solution.

## 8. A two-copy construction

On a finite graph of $V$ sites let $P$ be the law of two independent copies of the same spin system. Under $Q$ the copies have couplings $K_e+\delta_e$ and $K_e-\delta_e$ with $|\delta_e|\le K_e$, and the same field $H$. Denote the spins by $\sigma,\tau$, the disagreement set by $D$ and its complement by $A$. Within $D$, independently open each edge with equal endpoint spins in $\sigma$ with probability $1-e^{-4K_e}$. Close all other edges. Include isolated vertices among the open clusters $C$. Set

$$
 q_C=2\sum_{i\in C,\ j\in A,\ i\sim j}\delta_{ij}\sigma_j,\qquad
 W_{\rm cl}=\prod_C\operatorname{sech}q_C.
$$

Conditional on $D$, the agreement spins and the open edges, every cluster has a common sign. The bond identity
$e^{2K_e\sigma_i\sigma_j}=e^{-2K_e}[1+(e^{4K_e}-1)\mathbf1_{\sigma_i=\sigma_j}]$
makes the signs independent and fair under $P$. Under $Q$ each sign acquires a factor $\exp(\pm q_C)$. Summing over signs gives

$$
 \mathbb E_Q W_{\rm cl}=\frac{Z(K,H)^2}{Z(K+\delta,H)Z(K-\delta,H)}.
 \tag{23}
$$

For an event independent of the cluster signs given the other variables, inserting its indicator on the left multiplies the right side by its probability under $P$. Take $\delta=K$ on horizontal bonds and $\delta=-K$ on vertical bonds. Each reference system consists of independent chains, giving

$$
 p=p_1(2K,H)+\lim_{V\to\infty}\frac{\log\mathbb E_Q W_{\rm cl}}{2V}\le p_1(2K,H),\qquad
 p_1(J,H)=J+\log(\cosh H+\sqrt{\sinh^2H+e^{-4J}}).
$$

Alternatively, for edges pointing right and up from $(x,y)$ choose $\delta/K=(-1)^x$ and $(-1)^y$, respectively. On an even torus the reference systems split into staggered four-site squares, giving $p\le p_\square=\tfrac14\log Z_\square(2K,H)$, where each square has four edges. Keep all clusters contained entirely in one selected row out of every four. Let $W_0$ denote the product for one selected row. Different selected rows use disjoint plaquettes from each copy and independent edge variables. With row length $n$ and a multiple of four rows we obtain

$$
 p_V\le p_\square+\frac1{8n}\log\mathbb E_Q W_0\le p_\square .
$$

Group horizontal and vertical lines by orientation and coordinate modulo 4. For each of the eight groups define $G_g$ as the product of $\operatorname{sech}^4 q_C$ over singleton clusters on those lines and $\operatorname{sech}^8 q_C$ over other clusters contained in such lines. Singletons occur twice, other straight clusters once. Dropping clusters that turn and applying Hölder's inequality gives $\mathbb E_Q W_{\rm cl}\le\prod_g(\mathbb E_QG_g)^{1/8}$.

### 8.1. Error from a cutoff on cluster size

Let $m_i$ denote the size of the cluster containing site $i$, set to zero at agreement sites. For $M\ge1$ set $\mathcal A_M=\{\max_i m_i\le M\}$. Inserting $\mathbf1_{\mathcal A_M}$ in the expectation in (23) gives $p_{M,V}=p_V+(2V)^{-1}\log P(\mathcal A_M)$. On the isotropic square lattice put $d=16K/(1-e^{-16K})$, with limiting value 1 at $K=0$. Then

$$
 0\le p_V-p_{M,V}
 \le\frac d{2V}\sum_i P(m_i>M)
 \le\frac{d\chi_V}{4(M+1)},\qquad
 \chi_V=V^{-1}\operatorname{Var}\Big(\sum_i\sigma_i\Big).
 \tag{24}
$$

Conditional on the two spin configurations, the events $\{m_i\le M\}$ are decreasing in independent edge variables, so their intersection probability is at least the product of their probabilities. Closing all edges incident to a site has probability at least $e^{-16K}$. For the conditional failure probability $t_i$, the secant bound $-\log(1-t_i)\le d t_i$ and Jensen's inequality give the first estimate. For the second, use $\sum_i m_i=\sum_C |C|^2$ and $\mathbb E_P\sum_C |C|^2=V\chi_V/2$. The latter follows by computing the variance of the difference of the two total magnetizations using the independent cluster signs.

For fixed $M$, joining rectangles multiplies the constrained weight by at most $e^{2K}$ per added bond. Requiring that bond to be closed gives a factor of at least $e^{-2K}$. The per-site limit $p_M$ therefore exists. Force all edges crossing grid lines at spacing $r=\lfloor\sqrt M\rfloor$ to be closed. Each cluster then has size at most $r^2$ and the negative log probability cost per cut edge is at most $4K$. This gives the field-uniform estimate $0\le p-p_M\le4K/r$ without a susceptibility input.

## 9. Data and reproducibility

### 9.1. The polynomial table

The [coefficient generator](../src/coefficients.py) writes the weight in (1) as $w_*^{|S|}v_*^{e(S)}$ with $w_*=u^2z$ and $v_*=1/u$. It adds sites column by column, applies $\left(\begin{smallmatrix}1&1\\1&v_*\end{smallmatrix}\right)$ for each horizontal bond and inserts vertical bond and site weights within the new column. For $a+b\le N+1$ the area is at most $B_*=\lfloor(N+1)^2/4\rfloor$. The packing base is a power of two exceeding $\max_{0\le j\le N}\binom{B_*}{j}v_*^{2j}$. Each occupied site carries at most two forward bonds, so there are no carries between retained orders during transfer.

For $\Xi=\sum b_j w_*^j$, the logarithmic derivative coefficients $h_j=[w_*^j]w_*\partial_{w_*}\log\Xi$ satisfy $h_j=j b_j-\sum_{i=1}^{j-1}h_i b_{j-i}$. Equations (6), (4) and (7) give $v_*^nD_n(1/v_*)$. Evaluate at $v_*=2,\ldots,N+3$, use the first $n+1$ points for Newton interpolation and check all remaining points. A column of height $a$ has $2^a$ states. The largest short side at $N=26$ is 13.

### 9.2. Arithmetic for the interval endpoints

The [evaluation program](../src/pressure.py) uses integers and fractions for rational $u,z$. For the integral kernel set $x=t^L\in[0,1]$ and integrate the following expansion term by term,

$$
 \frac1{(1+x)^2}=\frac49\sum_{j=0}^{M-1}(j+1)\left(\frac{1-2x}{3}\right)^j+R_M,\qquad
 |R_M|\le\frac{1+2M/3}{3^M}.
$$

The remainder follows from the absolute tail at ratio $1/3$. Multiply the bound by $z^k/k-z^{2L-k}/(2L-k)$ for each integral in (8) and sum with weights $|k c_k|$. For logarithms, extract an integer power of 2 to leave $1\le x\le2$. Put $b=(x-1)/(x+1)$ and use $2\sum_{j=0}^{M-1}b^{2j+1}/(2j+1)$ for $\log x$, with error at most $2b^{2M+1}/((2M+1)(1-b^2))$. Compute $\log 2$ the same way. The default is $M=42$. An integer square root gives a rational upper enclosure for $1/\sqrt N$ in (5). Round the lower endpoint down and the upper endpoint up to 14 decimal places.

### 9.3. Reproduction commands

Run these commands from the repository root with Python 3.9 or later. All scripts use the standard library.

```sh
python -B src/pressure.py --u 1/2 --z 1/2 --order 26 --quantity beta-f
python -B scripts/verify.py
python -B scripts/examples.py
python -B scripts/generate.py --order 26 --jobs 4
```

| Check | Scope and criterion |
|---|---|
| [Regeneration](../scripts/generate.py) | Recompute orders 1 through 26 from rectangles and compare all 377 integers with [D.csv](../data/D.csv). |
| [Independent enumeration](../scripts/verify.py) | On a $9\times9$ torus fix one minus spin and enumerate sets of up to four minus spins. Multiply by $81/j$ for sets of size $j$ and compare the first four complete polynomials. |
| One-site conditional recursion | Compare 10 orders at each of 21 values of $v_*$ for 210 exact checks. |
| Single-temperature extraction | Recover 152 entries through order 16 using 112-bit digits. This shares the rectangle transfer with interpolation. |
| Finite-volume magnetization | Check 1,728 Chebyshev and 432 Fejér inequalities on periodic lattices of sizes $3\times3$, $3\times4$ and $4\times4$. |
| Residual moments | Test both sides of (14) against $x^j(1-x)^k$ with $j+k\le26$ at 12 rational low-temperature inputs. Eighth powers remove the radical in all 4,536 comparisons. |
| Two copies | Enumerate both spin configurations and all eligible auxiliary edges on a four-site square for six rational weight pairs in (23). |
| Enclosures | Check three independent-spin logarithms and compare with three floating-point quadratures of (12). The [examples script](../scripts/examples.py) recomputes [12 pairs of pressure intervals](../results/examples.csv). |

Both generation scripts compare against the published files by default. Use `--output` with a fresh file name to save new data. Floating-point quadrature of (12) is a numerical check only. The other arithmetic checks use integers or rational numbers. The finite tests cover the implementations within the ranges shown.

---

**AKF-0** · [CC BY 4.0 for this manuscript and accompanying data](https://creativecommons.org/licenses/by/4.0/) · [MIT for code](../LICENSE). External works retain their respective licenses.
