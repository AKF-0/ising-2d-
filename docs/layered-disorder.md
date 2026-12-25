# 15. Matching bond statistics and changing the weak-field response

**AKF-0** · [All topics](project-overview.md#research-topics) · [Exact checks](../scripts/check_layered.py)

Can two layered ferromagnets have identical bond structure factors and different disorder-averaged susceptibilities? We give an exact construction matching the bond statistics. The infinite-volume magnetic response below is a prediction of a proof draft.

## A four-letter example

All couplings and the field $H=\beta h$ are dimensionless. The block-length parameter satisfies $\lambda_0>0$.

Use a fixed horizontal coupling $K_x$ on the square lattice. All vertical bonds in column $i$ have coupling $K_i=K_0+a x_i/2$ with $K_0>a/2>0$. To construct the column sequence, draw a word $W$ of four signs. Select its number $w$ of plus signs from the table, then choose uniformly among words with that count.

| Law | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| A | 1/4 | 0 | 3/4 | 0 |
| B | 0 | 3/4 | 0 | 1/4 |

Both laws give $\mathbb E w=5/2$ and $\mathbb E[w(w-1)]=9/2$. Every pair of distinct positions thus has the same joint law. Only B can produce an all-plus word.

For word length $b$, draw $m\ge1$ with probability $(1-e^{-\lambda_0 b})e^{-\lambda_0 b(m-1)}$ and set $L=bm$. Concatenate $m$ copies of the same word, then $m$ copies of its sign reversal in the original order. Append one neutral column with probability $1/2$. Use independent blocks, size-biasing the block at the origin by its full length and choosing the origin uniformly inside it. This makes the sequence stationary.

Sample A always uses law A. Sample B uses law B with probability $e^{-\eta L}$ and law A otherwise, with $\eta\ge0$. Both have the same block lengths and vanishing signed sum in each block. Given the block geometry, any two columns reduce to at most two distinct word positions per block. Thus all two-point bond correlations and their Fourier transforms match. In sample B a block with an all-strong first half of length $L$ has probability
$$
 (e^{\lambda_0 b}-1)P_B(w=b)e^{-(\lambda_0+\eta)L}
$$
under ordinary block sampling. Sample A excludes such blocks.

## Matching any prescribed finite order

Given $k\ge2$, take $b=4\lceil k/2\rceil$ and $D=\{b/4,\ldots,b/4+k\}\cup\{b\}$. Form
$$
 d_w=\prod_{v\in D,\ v\ne w}(w-v)^{-1}.
$$
Normalize the negative and positive parts separately to obtain A and B. Lagrange interpolation gives $\sum_w d_w Q(w)=0$ for every polynomial of degree at most $k$, by comparing the coefficient of degree $k+1$. For $j$ specified positions with $r$ plus signs, the conditional probability of that pattern is
$$
 \frac{(w)_r(b-w)_{j-r}}{(b)_j},
$$
using falling factorials. Its degree is $j$. Therefore any $j\le k$ columns agree in distribution, including columns that copy the same position of a word. The construction changes with $k$.

A strong-field log coefficient of order $j$ involves connected collections of flipped sites with at most $j$ occupied columns. Vertical boundary bonds stay in those columns and horizontal couplings are fixed. Averaging the coefficient thus gives the same answer through order $k$. The same holds for the first $k$ Lee–Yang cosine moments by the logarithmic expansion. The [script](../scripts/check_layered.py) checks 6,541 pattern classes including the empty pattern for $2\le k\le32$, using exact fractions. It also checks that the next all-plus probability differs.

## Which rare regions matter?

Write $\delta=-\log\tanh K_x-2K_0$, assume $a/2<\delta<a$, and put $g=a-\delta$. A strong column has $\tanh K_x\,e^{2K_i}=e^g$. The proposed strip estimate gives a longitudinal correlation length of order $e^{gL}$ in a width-$L$ strong region. Its contribution to the averaged magnetization scales as
$$
 \sum_{L=b,2b,\ldots} L e^{-\lambda L}
       \min(1,H L e^{gL}),\qquad \lambda=\lambda_0+\eta.
$$
One factor $L$ counts possible positions of the origin in the strong half. Split at $H L e^{gL}\approx1$. Below the split the sum is proportional to $H\sum L^2 e^{(g-\lambda)L}$. Above it the exponentially decreasing tail starts at a length of order $\log(1/H)/g$. With $s=\lambda/g$ and $u=\log(1/H)$ the resulting prediction, up to positive multiplicative constants, is

| Sample | Magnetization as $H\downarrow0$ |
|---|---|
| A | $H$ |
| B with $0<s<1$ | $H^s u^{1+s}$ |
| B with $s=1$ | $H u^3$ |
| B with $s>1$ | $H$ |

For instance, $a=\log4$, $K_0=(\log8)/2$ and $\tanh K_x=3/64$ give $g=\log(3/2)$. Choose $\lambda_0=g/2$. At $\eta=0$ the predicted response of B is of order $H^{1/2}u^{3/2}$. Both magnetizations vanish, while only B has a divergent sample-averaged susceptibility. A finite local susceptibility at almost every fixed site is compatible with this divergence.

The unresolved review steps are the uniform strip estimate and the upper bound on contributions from long regions outside the observation window. The finite marginal checks do not address those steps. For related finite-moment constructions see [Peled, Yadin and Yehudayoff](https://arxiv.org/abs/0801.0059).
