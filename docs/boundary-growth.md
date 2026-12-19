# Boundary growth in the square-lattice Ising model with a bulk magnetic field

**AKF-0** · Research note · [Free-energy series](results.md) · [Reproduction code](../scripts/check_boundary.py)

A rectangle can be extended either by adding rows or by opening one more site in a new row. The first description leads to a question about the number of binary constraints needed to use boundary Pfaffians. The second leads to a length sequence whose growth gives the same bulk pressure. We study exactly which information survives these two reductions.

| Result | Statement | Scope |
|---|---|---|
| [A](#a-parity-constraints-on-a-rectangular-cut) | Sharp parity count for one boundary Pfaffian per sector | Linear constraints on magnetic sources, positive weights |
| [B](#b-a-scalar-equation-for-growth) | Elimination of the one-site density and a rational distance series at every fixed correction order | Bulk field positive, arbitrary horizontal distance |
| [C](#c-the-strong-field-spectral-limit) | Semicircle limit for a rescaled part of the projected transfer spectrum | Fixed coupling, field tending to infinity |
| [D](#d-infinite-rank-after-summing-over-sectors) | Explicit leading Hankel minors and generic absence of a finite linear recurrence for the length sequence | At each fixed coupling, at most countably many positive field values excepted |

These are four claims in one argument. C and D use the same moment calculation. The statements are intended for scrutiny. They have not undergone peer review. The [literature comparison](#related-work-and-scope) specifies what we checked.

Use $K=\beta J>0$, $H=\beta |h_{\rm ext}|>0$ and pressure $p=-\beta f$. Write

$$
 x=\tanh K,\quad y=\tanh H,\quad v=e^{4K},\quad g=v-1,\quad z=e^{-2H},\quad a=z/v^2 .
$$

## A. Parity constraints on a rectangular cut

Consider a free rectangle of width $w\ge4$ and height $h\ge1$. Its entire top row is the ordered set of ports. Use coordinates $0\le i<w$, $0\le j<h$, with $j=0$ at the top. For a bond set $A$, let $\partial A$ denote its odd vertices. For a port set $S$ put $D=\partial A\triangle S$. A binary matrix $L$ gives the sector weights

$$
 F_\gamma(S)=\sum_{A:\,L1_D=\gamma}
       \prod_{e\in A}x_e\prod_{i\in D}y_i .
$$

Here $x_e,y_i\in(0,1)$ can be inhomogeneous. The total source parity is known from $S$. Count the rank of $L$ restricted to the even source space, over the two-element field.

**Claim A.** If $F_0(S)/F_0(\varnothing)$ for every even $S$ is the principal Pfaffian on $S$ of one skew matrix in port order, the rank is at least

$$
 r_*=\left\lfloor\frac{w-1}{2}\right\rfloor\left\lfloor\frac h2\right\rfloor .
$$

This rank suffices for every sector. The statement fixes the Pfaffian signs and permits arbitrary binary linear tests. It places no lower bound on nonlinear encodings or unrelated determinant formulas.

### Construction

Pair the interior columns from the left and the first $h-1$ rows from the top, leaving any final singleton in each direction. Use one parity per product block. Each block has at most four vertices on a face. Attach them to a common face vertex by edges of weights $y_i$. Connect the two outer columns and bottom row to a single exterior vertex along the other three sides, counting corners once. The ports and exterior vertex remain on one face. For $h=1$ all sites use the exterior vertex. The tests are independent even after fixing total parity since there is a vertex outside all blocks.

For each sector fix the odd block vertices, including the exterior vertex if necessary to give an even total. Toggle any reference edge set with precisely that boundary. This inverts the weights on the set and introduces a common factor. The remaining odd vertices are $S$ with the exterior vertex appended for odd $|S|$. Apply the [planar boundary Pfaffian identity, Theorem 1.1](https://arxiv.org/pdf/1801.04960#page=3). Clearing denominators makes it polynomial, so the inverted positive weights are allowed. This proves sufficiency.

### Necessity

Let $C$ be the even part of the kernel and abbreviate the zero-sector weight to $F$. Four cyclically ordered ports obey

$$
 \Delta=F(\varnothing)F(1234)-F(12)F(34)+F(13)F(24)-F(14)F(23)\ge0 .
$$

The asserted Pfaffian representation requires equality. To prove the sign, expand each coupling exponential in integer edge multiplicities, representing a field by a separate leaf edge. At physical vertices prescribe total odd set $S$ and require the field-edge parities to belong to $C$. Summing multiplicities gives $F(S)$ times a common product of hyperbolic cosines. In two copies sum over complementary splits of the quartet with character $(-1)^{|S\cap\{1,3\}|}$. Odd splits vanish and the sum is twice the defect times the common positive factor squared.

Fix the combined multiplicities. They must have physical odd set equal to the quartet and combined field parity in $C$. Label every copy of every edge. A coloring selects the first current, with even degrees off the quartet and field parities in $C$. The other current then satisfies its constraints. These colorings form a binary linear space, with equal weights by the binomial theorem. The character sum is zero or the size of the space. In particular a single combined current with constant positive character proves strictness.

A useful witness is a simple path from port 1 to 3 avoiding ports 2 and 4 and a nonempty $D\in C$. Require that after removing the path each component contains an even number of vertices of $D\triangle\{2,4\}$. Install edges with this odd set using spanning trees in the components, add the path and one field edge at each vertex of $D$. The isolated path forces identical color parities at 1 and 3. This gives strictness, also when port 2 belongs to $D$.

Let $l_{ij}$ be the columns of $L$. Their affine dimension is the rank on even sources. Sample the positions

$$
 {\cal R}=\{(i,j):1\le i\le w-2,\ i\text{ odd},\ 0\le j\le h-2,\ j\text{ even}\}.
$$

For $h=1$ the conclusion is immediate. Otherwise these $r_*$ columns are affinely independent. Indeed for a nonempty even dependence choose the leftmost selected position in the highest selected row, say $(i,j)$. From $(i-1,0)$ descend to row $j+1$, go right two steps, then return up column $i+1$. The enclosed column segment contains exactly one source. Take $(i,0)$ as port 2. The remaining sources communicate with a common outside top port 4. If the path touches bottom they all lie to the right. Otherwise the bottom connects the outside. Cyclically rotate the labels if needed. This is the strict witness above.

If $w$ is even or $h$ is odd, append the bottom right corner to the sample. The same proof works since in the former case the corner lies beyond the rightmost path column and in the latter the path stops above the bottom. This gives the required affine dimension.

For odd $w=2m+1$ and even $h$, suppose the rank were $r_*-1$. The sample would be an affine basis. Define $p_i=(i,h-2)$ for interior columns and take $p_0,p_{w-1}$ at the two bottom corners. Each even-indexed column vector at $p_i$ is an odd sum of sample columns. Any summand above row $h-2$ gives the previous witness at the highest such row. Among the remaining summands a point at horizontal distance at least two from $i$ gives the same witness at the extreme point away from $i$, with the other sources on one side. Only adjacent odd indices are possible, so exactly one is used. There are $m+1$ even indices and $m$ odd ones. Two even indices at distance two share a column vector. At least one is interior. The path around that interior point separates the two equal columns, a final strict witness.

### From sectors to pressure

With uniform weights denote the positive update of a single row by

$$
 T_{S,U}=x^{|U|}\sum_{B\subset E_{\rm row}}x^{|B|}y^{|S\triangle U\triangle\partial B|}.
$$

Given the occupied edges the sources uniquely determine their sector. Consequently adding two rows and summing their sectors gives $T^2$ on the full port response **before normalization**. The Walsh transform turns the column weight into independent two-state noise with diagonal $(1+x)/2$ and off-diagonal $(1-x)/2$, followed by the row multiplier $\prod_i(1+y\sigma_i)\prod_{i<w}(1+x\sigma_i\sigma_{i+1})$. If $\mu_w=\rho(T)^2$ is the two-row growth and $\lambda=\exp(p-2K-H)$, restoring the common hyperbolic cosines gives

$$
 \lim_{w\to\infty}\mu_w^{1/(2w)}
     =\frac{(1+x)^2(1+y)}{2}\lambda .
$$

The tests use Pfaffians for the individual sectors. For two cut matrices $A,B$ with one dummy port last and $D_x=\operatorname{diag}(x,\ldots,x,1)$, the normalized overlap is $\sqrt{\det(I-A D_x B D_x)}$. Indeed the sum of products of principal Pfaffians with the selected diagonal weights is the block Pfaffian with identity cross block, up to its constant sign, using opposite signs for the two skew diagonal blocks. Squaring gives the determinant. Positivity selects the root. The construction for adding a band fixes its top ports and the parity of its left column separately, leaving the bottom ports and the right exterior vertex on one face. The left parity is summed immediately.

## B. A scalar equation for growth

Fix exterior spins to plus. The boundary cost per site vanishes in the bulk. A minus site now costs $a$ and a bond between two minus sites contributes $v$. For a lower strip of height $h$ use columns indexed by minus sets and let $e(A)$ count vertically adjacent pairs in $A$. Write

$$
 C_h(A,B)=a^{|A|}v^{e(A)+|A\cap B|},\qquad
 \kappa_h=\rho(C_h),\quad T=C_h/\kappa_h,\quad
 TX=X,\quad Y^\top T=Y^\top,\quad Y^\top X=1.
$$

Here $T$ refers to this strip only. Set $P=XY^\top$, $G=T-P$, $N_{A,A}=1_{\{1\in A\}}$ at the upper site, $D=I+gN$, $b_h=Y^\top N X$. Give a new row activity $t=ca$ and let

$$
 V=\begin{pmatrix}1&t\\1&vt\end{pmatrix},\quad
 {\cal D}=\operatorname{diag}(I,D),\quad
 {\cal L}={\cal D}(V\otimes T),\qquad
 B={\cal D}(V\otimes G/a).
$$

The leading eigenvalue $l_h(c)$ of $\mathcal L$ equals $\kappa_{h+1}/\kappa_h$ at $c=1$. Let $Ue_i=e_i\otimes D^iX$ for the two new-row states $i=0,1$ and $S=I_2\otimes Y^\top$. Then $\mathcal L=aB+UVS$. Since $GX=0$ and $Y^\top G=0$,

$$
 S(I-sB)^{-1}U=\operatorname{diag}(1,1+g b_h+R_h),\qquad
 R_h=ca^2s J^{(h)}(a,c,s),
$$

$$
 J^{(h)}=(e_1^\top\otimes Y^\top)(I-sB)^{-1}
 \begin{pmatrix}G/a\\vDG/a\end{pmatrix}\frac{gNX}{a}.
 \tag{1}
$$

Only the negative endpoints carry a correction. A two-dimensional determinant at $s=a/l_h$ gives

$$
 F(l_h)=ca(1+g b_h+R_h),\qquad F(l)=\frac{l(l-1)}{vl-g}.
 \tag{2}
$$

In particular $\partial_c\log l_h|_{c=1}=b_{h+1}$ by insertion of a minus indicator. Differentiate (2) including the change in $s$. This yields
$b_{h+1}=(F(l_h)+a R_{h,c})/(l_h F'(l_h)+a s R_{h,s})$.
The two boundary densities have the same limit. With $R$ denoting the height limit and subscripts denoting partial derivatives at fixed remaining variables, we obtain the first part of **Claim B**,

$$
 \boxed{[F(\lambda)-a(1+R)]\,[\lambda F'(\lambda)+a sR_s]
        =ag[F(\lambda)+aR_c],\qquad (c,s)=(1,a/\lambda).}
 \tag{3}
$$

At finite height the residual is exactly $ag(b_h-b_{h+1})(l_h F'(l_h)+a s R_{h,s})$. The root near $a=0$ with $\lambda(0)=1$ is unique as a formal series since the derivative of the residual in $\lambda$ is 1 there. Equation (3) still requires the full function $R$.

### Limits and control at the physical point

Here are details justifying the infinite strip step. We use [multivariate Lee–Yang nonvanishing](https://arxiv.org/abs/1205.6643) for site fugacities $|z_i|<1$ in the broken-bond convention. A fixed plus neighbour reduces the local fugacity. In finite volume, writing the partition function as $A+z_i B'$ gives $|B'/A|\le1$ at fixed other fugacities. Thus the log of the ratio for freeing a plus site is analytic for $|z|<1$, vanishes at 0 and has real part bounded by $\log 2$. Its Taylor coefficients of orders $j\ge1$ have absolute value at most $2\log 2$ by taking Fourier coefficients of the nonnegative harmonic function $\log 2-\Re\log(1+z_i B'/A)$.

Coefficients of the multivariate log have connected support, since zeroing all variables outside a disconnected set factors the partition function. A change at graph distance $d$ therefore affects the log ratio only from order $d+1$. These two facts give local convergence of the ratios as boundaries recede. For fixed products of minus indicators, vary the finitely many corresponding fugacities by factors near 1. On each compact subdisk the resulting partition ratios are bounded uniformly, by successively applying the single-site bound to numerator and denominator. Cauchy differentiation and stabilization of the connected coefficients give analytic limits. In particular $b_h$ converges. Integrating the new-row density divided by $t$ from $0$ to $a$ gives $\log l_h(1)$. The integrand is bounded by $v^3$ by conditioning on the three neighbours. Hence the limit exists and telescoping the logarithms of $\kappa_h$ identifies it with $\log\lambda$.

In symmetric coordinates let $u$ be the positive unit vector for $T$, $V_*$ the symmetric version of $V$ with off-diagonal $\sqrt t$, and put

$$
 B_*={\cal D}^{1/2}[V_*\otimes(T-uu^\top)]{\cal D}^{1/2},\qquad
 {\cal L}_*={\cal D}^{1/2}(V_*\otimes T){\cal D}^{1/2}.
$$

These matrices are similar to $aB$ and $\mathcal L$ respectively. The basic bond matrix is positive definite, so $0\preceq B_*\preceq{\cal L}_*$. Write $e=e_0\otimes u$ and $\omega=e_1\otimes D^{1/2}u$. At $c=1$ both strip transfers have second-to-first eigenvalue ratio at most $z$. To see this, for the unnormalized transfer $C$ on $m$ sites, $n^{-1}\log\operatorname{tr} C^n$ has coefficients bounded by $m/j$ at order $j$ by factoring the periodic-strip polynomial in $z$. Use $n\ge3$. At zero $C$ is a rank-one projection. Its analytic complementary block starts at first order, so this log agrees through $n-1$ with the log of the branch from 1. The coefficient bound extends that log to the disk and the positive real branch is Perron by simplicity. Thus the trace divided by the $n$th power of the leading root differs from 1 by at most $\exp(2m z^n/(1-z))-1$. Taking $n$th roots proves the ratio bound.

For $s_n^{(h)}=e^\top{\cal L}_*^n e$, $s_0^{(h)}=s_1^{(h)}=1$, the ratio $s_{n+1}^{(h)}/s_n^{(h)}$ frees an end site in a new row of $n$ active sites. The other sites of that row are pinned plus. Its log differs from $\log l_h$ by at most $4\log(2) z^{n+1}/(1-z)$ by the distance argument, including the trivial bound at $n=0$. Summing over $n$ proves that the squared overlap of $e$ with the normalized leading vector is at least $\tau=\exp[-4\log(2) z/(1-z)^2]$. Since $B_* e=0$, the bound on the second eigenvalue on the enlarged strip gives

$$
 0\preceq B_*\preceq l_h(1)[1-(1-z)\tau] I .
$$

Consequently $1+gb_h+R_h=\omega^\top(I-sB_*/a)^{-1}\omega$ converges by a geometric series at the physical point uniformly in height. For $c$ near 1 the two outer factors $\operatorname{diag}(I,\sqrt c\,I)$ change the bound continuously. Differentiating in $s$ or $c$ costs at most a factor proportional to the power. Each fixed power uses finitely many local moments, which justifies the limits in (3).

### All distances at a fixed order

For $J=\lim_h J^{(h)}$ define $J_k=[a^k]J$ coefficientwise in $s$. The second part of **Claim B** is

$$
 J_k(c,s)=[a^k]J^{(k+1)}(a,c,s)
  =\frac{P_k(c,gs)}{(1-gs)^{k+1}},\qquad
 \deg_2 P_k\le 2k+1,\quad \deg_c P_k\le k .
 \tag{4}
$$

Here $\deg_2$ is degree in the second argument. A fixed order thus requires only $2k+2$ initial distance coefficients.

**Depth bound.** Multiply $[s^{L-1}]R_h$ by $a^{L-1}$, $L\ge2$. The result sums over words $n_1,\ldots,n_L$ starting and ending in 1, with factor $\prod_{i<L}V_{n_i,n_{i+1}}$ times

$$
 W_h=Y^\top D^{n_1}G D^{n_2}\cdots G D^{n_L}X .
$$

Expanding $G=T-P$ cuts the word at any subset of the gaps with alternating signs. Each subword $I$ contributes the expectation of $v^{\sum_{i\in I}n_i N_i}$ in the lower strip. In the log of this expectation a connected multiset with first-row multiplicities $m_i$ acquires the factor
$\prod_{i\in I}(1+n_i(v^{m_i}-1))-1$.
Expand this over nonempty marked subsets and exponentiate. A marked cluster can occur only within one subword. Every gap crossed by no marked span therefore cancels between cutting and retaining that gap. In a surviving term the sum of horizontal spans is at least $L-1$. Each cluster costs at least one plus its horizontal and vertical spans by a spanning-tree count. Reaching row $h+1$ costs at least $h$ additional powers. Thus $W_h=O(a^L)$ and $W_\infty-W_h=O(a^{L+h})$. The last top transition also costs at least one $a$. Dividing by the prefactors in (1) gives the stated depth bound.

**Denominator.** Normalize $X_\varnothing=1$. At zero $X=e_\varnothing$ and $Y=\mathbf1$. Let $b_i=e_{\{i\}}-e_\varnothing$, $\ell_i(A)=1_{i\in A}$ and $P_1=\sum_i b_i\ell_i^\top$. Direct expansion gives

$$
 G=agP_1+a^2G_2+O(a^3),\qquad
 B_0=g\Pi,\qquad
 \Pi=\begin{pmatrix}P_1&0\\DP_1&0\end{pmatrix},\qquad \Pi^2=\Pi .
$$

The inverse at zero is $I+gs\Pi/(1-gs)$. At order $k$, at most $k$ factors $s(B-B_0)$ separate at most $k+1$ such inverses. Clearing the denominator gives both degree bounds in (4). This is a coefficient identity. At general physical fields the distance expansion at the physical root and the final pressure expansion in $z$ are controlled separately.

## C. The strong-field spectral limit

Let $S_+$ shift the positive half-line to the right and $E_{11}$ project onto its first site. Define

$$
 K_c=(2g-2+c)I+g(S_++S_+^\top)+g(c-1)E_{11},
 \qquad m_k(c)=\langle1|K_c^k|1\rangle .
$$

Then the numerator in (4) satisfies

$$
 P_k(c,1)=g^3m_k(c). \tag{5}
$$

**Proof.** In the expansion of (1) only $k$ insertions of $sB_1$, with $B_1=[a]B$, can give pole order $k+1$. Each intervening inverse contributes its projection $\Pi$ at the pole. In the basis $(b_i,Db_i)$ of its image, with $A_h$ the path adjacency matrix and $D_h$ the degree matrix,

$$
 (\ell_i^\top G_2 b_j)_{ij}=-2gI+g^2(D_h+A_h).
$$

Indeed $C_h b_j$ contributes $ag$ at the singleton $j$ and $a^2g v^{1_{|j-l|=1}}$ at the pair $\{j,l\}$. Divide by $\kappa_h=1+ha+O(a^2)$ and subtract $\ell_i^\top P b_j=ga^2+O(a^3)$. The extra top-row term gives $\Pi B_1\Pi/g=(-2+c)I+g(D_h+A_h)+cgE_{11}$ in these coordinates. At $h\ge k+2$ the far endpoint is unreachable in $k$ steps. The projected right and left data of (1) at zero are $g^2e_1$ and $ge_1^\top$ in the half-line basis. Substituting $s=1/g$ proves (5).

**A sum across orders.** Set $u=gs$, $b=aug$, $d=1-u-au(2g-2+c)$ and $Q=2/(d+\sqrt{d^2-4b^2})$, with the branch from zero. Keeping $g^3m_k(c)u^k/(1-u)^{k+1}$ at each order and the constant $g^4$ gives

$$
 J_{\rm lead}=g^4+\frac{g^3Q}{1-b(c-1)Q}.
 \tag{6}
$$

Indeed eliminating the first site of a homogeneous half-line gives $Q=1/(d-b^2Q)$, followed by a shift of the first diagonal entry. At $c=1$ the expansion parameter in operator norm is at most $a u\|K_1\|/(1-u)\le1/3$, since $\lambda\ge1$, $g/v^2\le1/4$ and $\|K_1\|\le v^2$. The power $u^k$ in this convention fixes some lower pole terms as well.

**Size of the omitted contribution.** Directly $J_0=g^3(g+1/(1-u))$. At $s=0$, (1) gives $J=vg^2\operatorname{Cov}(N_0,N_1)/a^2$ for neighbouring sites on the lower boundary. Each of these sites has three neighbours. Its negative probability is $a+(3g-1)a^2+O(a^3)$ and their joint probability is $va^2[1+(4g-2)a+O(a^2)]$ by counting the four neighbours exterior to the pair. Hence $J_1(c,0)=4vg^3(g-1)$. Substituting (6) instead of the full kernel in (3) gives a branch $\lambda_{\rm lead}$ with

$$
 \log\lambda-\log\lambda_{\rm lead}=4vg^3(g-1)a^5+O(a^6).
$$

Here $s=a+O(a^2)$ and the missing part of $aR$ contributes before its derivatives. At $v=2$ exact coefficient extraction in the supplied code gives $2a^6$ as the first difference.

### The measure at real field

For $c=1$ let $\mu_{a,h}$ be the spectral measure of $B_*/a$ at $\omega$ and put $d\nu_{a,h}(\xi)=\xi\,d\mu_{a,h}(\xi)/a^2$. By (1),

$$
 J^{(h)}(a,1,s)=\int\frac{d\nu_{a,h}(\xi)}{1-s\xi}.
$$

The strip ratio bound gives support in $[0,v^3(1+va)]$. At fixed $a>0$ mass is uniformly bounded in $h$ and every moment has a limit by the local moment argument above. This defines a unique positive measure $\nu_a$. Write $j_d(a)=[s^d]J(a,1,s)$. Each such moment is analytic for $|a|<v^{-2}$ by the local argument, with the apparent singularity at zero removable by the depth bound.

For integers $p_0\ge n+1$ the following finite difference identity holds,

$$
 \int (\xi/g)^{p_0}(\xi/g-1)^n\,\frac{d\nu_a(\xi)}{g^3}
     =a^n m_n(1)+O(a^{n+1}). \tag{7}
$$

Indeed for $d\ge k+1$, (4) expresses $[a^k]j_d/g^{d+3}$ as
$g^{-3}\sum_{l=0}^{2k+1}[u^l]P_k(1,u)\binom{d-l+k}{k}$.
This is a polynomial in $d$ of degree at most $k$ with leading coefficient $m_k(1)/k!$ by (5). Take the $n$th forward difference at $p_0$.

**Claim C.** Restrict $\nu_a/g^3$ to $\xi>g/2$ and send $\xi$ to $X=(\xi/g-1)/a$. As $a\downarrow0$ the resulting measures converge weakly and in moments to

$$
 \boxed{d\sigma_g(X)=
 \frac{\sqrt{4g^2-(X-2g+1)^2}}{2\pi g^2}
 \,1_{[-1,\,4g-1]}(X)\,dX.}
$$

For a fixed moment $n$ take $p_0\ge2n+3$. By (7) at order $2n+2$, the mass below or at $g/2$ weighted by $(\xi/g)^{p_0}$ is $O(a^{2n+2})$. Above that cutoff the weight is bounded below and the scaled moment of order $2n+2$ is bounded. Since $|1-(\xi/g)^{p_0}|\le C a|X|$ there, removing the weight costs $O(a)$ in the scaled $n$th moment. The limit is $m_n(1)$. The half-line sine transform gives the multiplier $2g-1+2g\cos\theta$ with weight $2\sin^2\theta\,d\theta/\pi$ at the first site. Its image is the stated compactly supported, moment-determinate distribution. The moment bounds imply tightness. This limit concerns a selected part of a projected spectrum. It leaves the spectral type at a fixed finite field open.

## D. Infinite rank after summing over sectors

For $r\ge0$, $p_0\ge2r+1$ and $0\le i,j\le r$, set $H_{ij}=j_{p_0+i+j}(a)/g^{p_0+i+j+3}$. Then

$$
 \boxed{\det H=(ga)^{r(r+1)}(1+O(a)).} \tag{8}
$$

Change both monomial bases from $x^i$ to $(x-1)^i$ by unit triangular transformations. Apply (7) with $n=i+j$ and take out $a^i$ and $a^j$ from the corresponding row and column. The remaining limiting matrix is the Gram matrix of $K_1^i e_1$. Their coordinates are triangular with diagonal $1,g,\ldots,g^r$, proving (8).

At fixed $g>0$ each analytic determinant has at most isolated zeros in $0<a<v^{-2}$. Take the union over the integer pairs $(r,p_0)$. Outside this at most countable set, even arbitrarily late tails have unbounded Hankel rank. A constant-coefficient recurrence of bounded order would bound their rank. Thus $J(a,1,s)$ is generically nonrational in $s$.

**Claim D for a physical sequence.** Let $s_n$ be the height limit of $s_n^{(h)}$ defined in B. For $n\ge1$ this is the relative partition weight of an active interval of $n-1$ sites in the added row with both ends pinned plus, divided by the weight with the entire row pinned plus. It includes all source sectors. Put $b_\infty=\lim b_h$ and $M(q)=1+gb_\infty+a^3qJ(a,1,aq)$. Then

$$
 \boxed{\sum_{n\ge0}s_n q^n=
 \frac{1-qvaM(q)}{1-q-qa(v-gq)M(q)} .} \tag{9}
$$

Indeed with $U_*=(e,\omega)$, $\mathcal L_*=B_*+U_*V_* U_*^\top$. The two projected resolvent entries for $B_*$ are $1,M_h(q)$ with off-diagonal zero. Invert the resulting two-dimensional matrix and take the height limit coefficientwise. The fractional linear transformation in (9) has determinant $aq^2$. Thus the physical length series is rational exactly when the projected kernel is rational. This proves the generic recurrence obstruction even after summing sectors. It extends to even lengths because $s_n$ are moments of a positive measure on a common compact nonnegative interval and squaring is injective there. Finite rank for the even moments would force that measure to have finite support.

The overlap estimate in B gives $\lim_n s_n^{1/n}=\lambda$. Equation (8) constrains reproduction of the **whole sequence**. It does not rule out a formula for this single number.

## Related work and scope

A targeted search of paper titles, abstracts and indexed text used planar Ising boundary Pfaffians, magnetic-source sectors, high-field transfer spectra, half-plane magnetization, Jacobi measures and Hankel rank as search terms. These are the nearest comparisons we identified. Priority remains open.

| Prior work | Distinction used here |
|---|---|
| [Aizenman, Duminil-Copin, Tassion and Warzel](https://arxiv.org/abs/1801.04960) explain planar boundary Pfaffians with currents. [Loebl and Masbaum](https://arxiv.org/abs/0908.2925) establish optimality for the Arf-invariant formula. | A uses the planar identity. Its cost counts binary linear tests on field sources for all port sets on one rectangular cut. |
| [Gamarnik and Katz](https://arxiv.org/abs/0807.1551) use marginal probabilities on modified lattices to compute free energy and surface pressure. [Fröhlich and Rodriguez](https://arxiv.org/abs/1205.6643) discuss Lee–Yang analyticity. | B isolates the density elimination (3) and the depth and degree bounds (4). Marginal representations, analytic continuation and the Schur complement are background tools. |
| [Chelkak, Hongler and Mahfouf](https://arxiv.org/abs/1904.09168) represent half-plane magnetization using a Jacobi measure. [Hucht](https://arxiv.org/abs/2103.10776) expresses an open rectangle partition function through Hankel and Toeplitz determinants. | C and D concern the projected extra-row kernel in a uniform **bulk** field and the interval weight in (9). The semicircle law of a constant half-line Jacobi matrix and the relation between Hankel rank and recurrences are standard. |

## Reproduction

Run from the repository root with Python 3.9 or later and assertions enabled.

~~~sh
python -B scripts/check_boundary.py
python -B scripts/check_boundary.py --real
~~~

The first command uses the standard library. The second adds a NumPy check of real strips. The reference run used Python 3.9.7 and NumPy 1.20.3.

| Check | Scope and observation |
|---|---|
| Parity lower bound | All 29,212 subspaces of the even sources on a $4\times2$ rectangle. On $4\times4$ all 32,768 tests of rank at most one fail. On $5\times2$ all 512 fail on at least one quartet. |
| Row projection | Exact agreement on 528 port components across widths 4, 5, 6. |
| Kernel | $v=2,3,6,9$, heights 8 and 9, orders 0 to 7 and distance indices 0 to 20, including the derivative in $c$. The code tests the denominator after multiplication and checks the value at the pole. |
| Pressure | All four series through order 11 agree by exact arithmetic with the independent [rectangle table](../data/D.csv) after conversion from $z$ to $a$. |
| Limiting moments | Forward differences through order 7 and exact elimination of the limiting Gram matrix through index 16. |
| Real strips | Heights 2 to 6 at $(K,H)=(0.19,0.32),(0.35,0.20),(0.44,0.03),(0.62,0.10)$. Largest absolute residual in the reference run below $4.3\times10^{-15}$. |

For example at $x=1/2$, $y=9/10$ the order-11 series and the [Lee–Yang bound](results.md) $z^{12}/(12(1-z))$ give

$$
 2.1389035496574810\ \le\ \lim_{w\to\infty}\mu_w^{1/(2w)}
 \ \le\ 2.1389035496574812 .
$$

The interval uses rational outward rounding. The program reports the endpoints multiplied by $10^{16}$. These checks cover finite cases. They do not test priority.

**AKF-0** · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for the note · [MIT](../LICENSE) for the code.
