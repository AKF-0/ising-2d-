# Layer order and winding paths

**AKF-0** · [All topics](project-overview.md#research-topics) · [Worked examples](../scripts/topic_examples.py)

The first study changes the graph at several scales. The second keeps the square lattice locally intact and identifies sites along one period. Throughout, $K=J/(k_BT)$ and $p$ is the logarithm of the partition function per spin in the thermodynamic limit.

## 03 Layer order

Start with one spin. At step $j$, arrange copies of the preceding square in a $b_j\times b_j$ array and retain only the outer frame. Join all remaining nearest neighbours, including those across seams, with coupling $J>0$. The index runs from small to large scales. We define $K_c$ by the onset of a positive right field derivative of $p$ at zero field.

For $b_j\ge4$, let

$$
S=\sum_{j\ge1}2^{1-j}\log b_j<\infty,\qquad
C_0=\log(8/3)-2\log(1-e^{-1}).
$$

**Conditional bound.** Using the [frame construction and contour estimate](https://github.com/certainpineapple/Ising-in-a-field/blob/archive-40/paper/carpets/frames.tex) and the [crossing recursions](https://github.com/certainpineapple/Ising-in-a-field/blob/archive-40/paper/carpets/crossings.tex) from the earlier *Ising in a field* collection, we obtain the proposed interval

$$
S-C_0\le 2K_c\le S+\log4 .
$$

The contour estimate gives the upper bound on $K_c$. For the other direction let $A_j$ be the probability of no horizontal crossing in independent bond percolation at open probability $1-e^{-2K}$. Take $A_0=e^{-2K}$, $m_1=b_1-1$ and $m_j=b_j-2$ thereafter. The crossing estimate gives $A_j\ge[1-(1-A_{j-1})^{m_j}]^2$. If $m_j A_{j-1}\ge1$ even once, the single-frame failure probability tends to one. The double-frame recursion and escape estimate are needed to infer disorder across seams. Otherwise each step gives

$$
-\log A_j\le 2[-\log A_{j-1}-\log m_j-\log(1-e^{-1})].
$$

Dividing by $2^j$ and summing gives the stated lower bound. The upstream geometric estimates remain part of the proof obligations.

**Example.** Use $b_j=4^j$ for $j\ge5$. In both constructions the fourth generation has side length 65,536 and 7,070,976 spins. Every subsequent generation has the same size in the two constructions, with volume growth exponent one.

| First four layers | $S$ | Implied interval for $k_BT_c/J$ | At $k_BT/J=0.30$ |
|---|---:|---:|---|
| 1024, 4, 4, 4 | 9.184200 | [0.189, 0.275] | Disordered |
| 4, 4, 4, 1024 | 4.332170 | [0.349, 0.822] | Ordered |

The phase comparison concerns the infinite graphs. Moving a large scale factor $B$ from the first to the $p$th layer multiplies its contribution to $S$ by $2^{1-p}$. With the other layers fixed, the ratio of late to early critical temperatures tends to $2^{p-1}$ as $B\to\infty$. For comparison, [fixed-rule carpets](https://arxiv.org/abs/2512.20295) have also been studied by extrapolating finite generations.

## 09 Winding on cylinders

Identify sites separated by $(P,Q)$ with positive integers $P,Q$ and $r=P+Q\ge3$. Write $u=e^{-4K}$, $z=e^{-2\beta|h|}$ and $\Delta_{P,Q}=p_{P,Q}-p$ for the cylinder correction. A connected term that fits on the plane without winding cancels in this difference.

The first coefficient that sees the identification comes from a minimal loop. A marked loop has $\binom rP$ possible step orders and $r$ choices of root. In the [series convention](results.md) this gives

$$
D_n=D_{n;P,Q}\quad(n<r),\qquad
D_r-D_{r;P,Q}=\binom rP u^r .
$$

**Area sum at fixed perimeter.** First expand in $z$, then extract the lowest power of $u$ from the difference. The proposed generating function sums every area at that power,

$$
[u^r]\Delta_{P,Q}=-z^r[s^Qv^P]\log\mathcal J(s,v;z),
\qquad
\mathcal J=\sum_{k\ge0}\frac{(-s)^kz^{k(k-1)/2}}{(z;z)_k(v;z)_k},
$$

where $(a;z)_k=\prod_{i=0}^{k-1}(1-az^i)$. The series in the logarithm is related to [periodic parallelogram polyominoes, Theorem 5.8](https://arxiv.org/pdf/1710.03568). For $(P,Q)=(2,2)$ the answer is $z^4(3+4z+2z^2)/[2(1-z^2)]$. Its leading factor $3/2$ agrees with $\binom42/4$.

Transfer calculations checked 135 leading coefficients for $P=Q=2,\ldots,10$ through series order 26. This check covers diagonal periods. Higher perimeter terms require additional winding geometries.
