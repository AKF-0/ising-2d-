# 二维有场 Ising 模型的压强、有限阶系数与误差界

**AKF-0**　·　研究手稿　·　[项目首页](../README.md)　·　[系数表](../data/D.csv)　·　[区间算例](../results/examples.csv)

给定前 $N$ 个强场系数，能把无限正方晶格的压强限制在多窄的区间内？下面构造一个可计算上界 $U_{N+1}$。对所有正温度和均匀实磁场，区间宽度至多为

$$
\boxed{\frac{1-\tanh((N+1)H)}{N+1}}, \qquad H=\beta |h|.
$$

例如 $e^{-4\beta J}=e^{-2\beta |h|}=1/2$ 时，取 $N=26$ 得 $0.84685228495464\le p\le 0.84685228550655$。计算包括系数、积分、对数和十进制向外舍入的误差控制。零场的同一公式给出 $1/27$ 的先验宽度。若已知零场精确压强，还能缩小区间。

第 1 至 4 节给出基本构造和同模型比较。第 5、6 节分析不同温区，单独列出低温渐近式所需的正则性条件。第 7、8 节记录其他解析结果及其适用范围。第 9 节说明如何重算数据。全场压强已有一致收敛的表示，计算任意高阶仍需要随阶数增长的格点信息。

## 1　模型、符号和热力学极限

取正方晶格最近邻铁磁作用。每条无向键只计一次，$\sigma_i=\pm1$，$J\ge0$，$\beta=(k_BT)^{-1}$。利用自旋翻转对称性把场取为非负，记

$$
\begin{aligned}
 K&=\beta J,\quad H=\beta|h|,\quad u=e^{-4K},\quad z=e^{-2H},\\
 Z_\Lambda&=\sum_{\sigma}\exp\left(K\sum_{\langle i,j\rangle}\sigma_i\sigma_j+H\sum_i\sigma_i\right),\\
 p&=\lim_{\Lambda\uparrow\mathbb Z^2}|\Lambda|^{-1}\log Z_\Lambda=-\beta f=2K+H+\Phi(u,z).
\end{aligned}
$$

$p$ 是每格无量纲压强，$f$ 是每格自由能。若 $p\in[a,b]$，则 $f\in[-b/\beta,-a/\beta]$。对矩形沿直线切开，删去每条键至多改变对数配分函数 $K$。用大矩形平铺再取极限，得到每格压强的存在性和边界无关性。对场的 Lipschitz 常数为 1。

提出全正构型的权重。负自旋集合 $S$ 内有 $e(S)$ 条键，边界有 $4|S|-2e(S)$ 条异号键。周期边界或外部全正边界下，归一化配分多项式均为

$$
 \Xi_\Lambda=\sum_{S\subseteq\Lambda}u^{2|S|-e(S)}z^{|S|}.
 \tag{1}
$$

周期格上全正构型每格贡献 $2K+H$。全正边界多出的项按周长增长。以下用周期格确定零点，用正边界矩形提取系数。

### 1.1　零点矩

由 [Lee–Yang 圆定理](https://doi.org/10.1103/PhysRev.87.410)，周期格的零点为 $e^{i\theta_j}$。把每个零点按重数赋质量 $1/|\Lambda|$。在 $|z|<1$ 展开对数，取极限得到

$$
 \Phi=\sum_{k\ge1}c_k(u)z^k,\qquad
 M_k=\int\cos(k\theta)\,d\mu_K(\theta)=-k c_k(u).
 \tag{2}
$$

这里 $\mu_K$ 是零点概率测度的弱极限。第 2 节说明每个固定阶系数在足够大的环面上稳定。实系数保证所有正弦矩为零，三角多项式稠密性给出极限的唯一性。由 $|k c_k|\le1$ 可在任意闭子盘交换级数和极限。对 $H>0$，每格磁化为

$$
 m=\partial_Hp
 =\int\frac{\sinh(2H)}{\cosh(2H)-\cos\theta}\,d\mu_K(\theta)
 =\tanh H\int\frac{d\mu_K(\theta)}{1-wx},
 \quad x=\cos^2(\theta/2),\quad w=\operatorname{sech}^2 H=\frac{4z}{(1+z)^2}.
 \tag{3}
$$

### 1.2　另一组系数与零场收敛

写 $\eta=w/4$，$a_n=\int x^n\,d\mu_K$。由 $|1-ze^{i\theta}|^2=(1+z)^2(1-wx)$ 和余弦展开，得到

$$
\begin{aligned}
 C_n&=\tfrac{4^n}{2}a_n
 =\tfrac12\binom{2n}{n}+\sum_{k=1}^n\binom{2n}{n+k} M_k,\qquad n\ge1,\\
 p&=2K+\log(2\cosh H)-\sum_{n\ge1}\frac{C_n}{n}\eta^n.
\end{aligned}
\tag{4}
$$

$M_n$ 的系数恰为 1，故两组数据逐阶唯一互换。记式 (4) 截至 $N$ 阶为 $P_N$。沿用 [Li 等人引理 5.2 及附录 E](https://github.com/DavetheSlayer/3d-ising-formalization-evidence/blob/7684b6cec54a9375f7e52d24d1ed847e0a1ce588/Ising-Galois.pdf) 的估计，取 $w_n=n/(n+1)$。函数 $x^n(1-w_n x)$ 在 $[0,1]$ 上递增，最大值 $1/(n+1)$。代入式 (3) 并用 $m\le1$，得 $a_n\le(n+1)^{-1/2}$。从而

$$
 0\le P_N-p=\frac12\sum_{n>N}\frac{a_n w^n}{n}
 \le \frac{w^{N+1}}{\sqrt N}\le\frac1{\sqrt N}.
 \tag{5}
$$

其中用到 $\sum_{n>N}n^{-3/2}\le2/\sqrt N$。该估计允许 $H\downarrow0$。式 (5) 的中间界直接从正项尾和提出 $w^{N+1}$ 得到。

## 2　有限矩形如何给出任意阶系数

设 $F_{a,b}=\log\Xi_{a,b}$，边长非正时置零。用 $\nabla_a F_{a,b}=F_{a,b}-F_{a-1,b}$ 表示后差分。对任意 $k\ge1$，

$$
 \begin{aligned}
 c_k&=[z^k]\left(F_{k,k}-2F_{k-1,k}+F_{k-1,k-1}\right)\\
 &=[z^k]\sum_{a=1}^{k}
   \left.\nabla_a^2\nabla_b F_{a,b}\right|_{b=k+1-a}.
 \end{aligned}
 \tag{6}
$$

**证明。** 先给每个格点独立的活动度。把一个单项式支撑外的活动度置零，若支撑不连通，配分函数按分量分解，对数中该单项式系数为零。总阶 $k$ 的连通支撑至多有 $k$ 个点。沿生成树加入格点，每次最多增加一个方向的跨度，所以最小包围盒 $r\times s$ 满足 $r+s\le k+1$。当环面两边都大于 $2k$ 时，这些支撑均能提升到平面，按平移类计算每格贡献。

同一平移类在正边界矩形中出现 $(a-r+1)_+(b-s+1)_+$ 次，其中 $q_+=\max(q,0)$。两方向各差分一次保留所有放得下的平移类各一次，得到第一行。各差分两次则只取包围盒恰为 $a\times b$ 的类。对 $a+b\le k+1$ 求和，先沿 $b$ 望远镜消去一阶差分，得到第二行。这样最长短边为 $\lfloor(k+1)/2\rfloor$。

### 2.1　整除性与降次

对 $n\ge1$ 定义

$$
 D_n(u)=\frac{C_n(u)}{(1-u)^n}\in\mathbb Z[u],\qquad
 \deg D_n\le n,\qquad D_n(0)=\tfrac12\binom{2n}{n}.
 \tag{7}
$$

先证分子整性。由 $z\partial_z\log\Xi=(z\partial_z\Xi)/\Xi$ 和常数项 1，式 (6) 给 $k c_k\in\mathbb Z[u]$，次数至多 $2k$。因此 $C_n$ 整系数且次数至多 $2n$。有限正边界矩形的每个非空集合都有边界，故 $M_k(0)=0$。

再证在 $u=1$ 的零点重数。固定边长大于 $2n$ 的周期格，令 $q=\tanh K$。以独立场自旋为基准，除去与场无关的因子和独立自旋配分函数后，只需展开

$$
 \log\mathbb E_{0,H}\prod_{\langle i,j\rangle}(1+q\sigma_i\sigma_j).
$$

$q^r$ 系数由总计 $r$ 条边的若干期望之积给出。每个期望是 $\tanh H$ 的偶次幂，指数为对应子图奇度点数，总指数至多 $2r$。因 $\tanh^2 H=1-4\eta$，该系数关于 $\eta$ 的次数至多为 $r$。于是 $\eta^n$ 系数在 $q=0$ 至少消失 $n$ 阶。有限格的这一系数已经稳定，且 $1-u$ 在 $q=0$ 有简单零点。用首项系数为 $\pm1$ 的 $(1-u)^n$ 作整多项式除法即得式 (7)。$u=1$ 处按多项式取值。

$$
 \begin{aligned}
 D_1&=1+u,\\
 D_2&=3+6u+5u^2,\\
 D_3&=10+30u+45u^2+31u^3,\\
 D_4&=35+140u+294u^2+364u^3+209u^4 .
 \end{aligned}
$$

[表格](../data/D.csv)的第 $(n,j)$ 行给出 $[u^j]D_n$。前 26 阶共 377 项，均为正整数。这里的正系数观察限于表内阶数。式 (4) 中矩的非负性适用于所有阶。

### 2.2　用一次温度代入恢复整行

给出 [Li 等人附录 B](https://github.com/DavetheSlayer/3d-ising-formalization-evidence/blob/7684b6cec54a9375f7e52d24d1ed847e0a1ce588/Ising-Galois.pdf) 整数提取方法在本模型中的参数。由 $a_n\le1$，当 $0\le u\le2/5$ 时，$|D_n(u)|\le(20/3)^n/2$。对节点 $2j/(5n)$，$0\le j\le n$，Lagrange 基多项式分子的系数绝对值之和至多 $(7/5)^n$，分母绝对值为 $(2/(5n))^n j!(n-j)!$。相加可得

$$
 \max_j |[u^j]D_n|\le\tfrac12(20/3)^n(7n)^n/n!
 \le\tfrac12(140\,\mathrm e/3)^n<2^{7n-1}.
$$

取 $B=2^{7N}$，一次计算所有 $B^nD_n(1/B)$，$1\le n\le N$。依次取模 $B$ 的代表元于 $[-B/2,B/2)$ 中，减去后整除以 $B$，即可按降幂顺序提取全部系数。此法允许负系数，代价是整数位数增长。正式数据用多个整数点插值产生，单次代入用于交叉检查。

## 3　全温全场的切比雪夫界

**定理。** 给定前 $N$ 阶系数，令 $L=N+1$，

$$
\begin{aligned}
 I_{k,L}(z)&=\int_0^z\frac{t^{k-1}-t^{2L-k-1}}{(1+t^L)^2}\,dt,\\
 U_L&=2K+H+\frac{\log(1+z^L)}{L}
       +\sum_{k=1}^{L-1}k c_k(u) I_{k,L}(z).
\end{aligned}
\tag{8}
$$

对 $K\ge0$ 和 $H\ge0$ 有

$$
 \boxed{0\le U_L-p\le\frac{1-\tanh(LH)}{L}
 =\frac{2z^L}{L(1+z^L)}\le\frac1L.}
 \tag{9}
$$

因而 $p=\lim_{L\to\infty}U_L$，收敛对全部温度、实场一致。场固定且非零时，式 (9) 至多为 $2e^{-2LH}/L$。磁化在零场可以有跳跃。

**证明。** 在式 (3) 中令 $C=\cosh(2H)$，$y=\cos\theta$，用第一类切比雪夫多项式 $T_L$。把正核乘以

$$
 \frac{T_L(C)-T_L(y)}{1+T_L(C)}.
$$

该因子介于 0 和 1 之间。分子能被 $C-y$ 整除，因此得到关于 $y$ 的至多 $L-1$ 次多项式。令新核的积分为 $m_L$。使用恒等式

$$
 \sinh a\,\frac{\cosh(La)-\cos(L\theta)}{\cosh a-\cos\theta}
 =\sinh(La)+2\sum_{k=1}^{L-1}\sinh((L-k)a)\cos(k\theta)
$$

即可算出积分。该式两边乘 $\cosh a-\cos\theta$ 后，中间各项由三项递推消去。代入 $a=2H$ 得

$$
 m_L=\frac{1-z^{2L}-2\sum_{k=1}^{L-1} k c_k(z^k-z^{2L-k})}{(1+z^L)^2}.
 \tag{10}
$$

被减去的核等于原核乘 $(1+\cos(L\theta))/(1+\cosh(2LH))$，故

$$
 0\le m-m_L\le m\,\operatorname{sech}^2(LH)\le\operatorname{sech}^2(LH).
 \tag{11}
$$

由强场极限 $\Phi(u,0)=0$，

$$
 p=2K+H+\int_H^\infty(1-m(K,s))\,ds .
$$

用 $m_L$ 代替 $m$，令 $t=e^{-2s}$，得到式 (8)。对式 (11) 积分即得式 (9)。通过压强连续性取 $H\downarrow0$，无需假设零场可微。

### 3.1　零场信息怎样用于非零场

误差 $E_L(H)=U_L(K,H)-p(K,H)$ 随 $H$ 单调不增，故还可取

$$
 E_L(H)\le\min\left\{\frac{1-\tanh(LH)}L,\;U_L(K,0)-p(K,0)\right\}.
$$

[Onsager 零场解](https://doi.org/10.1103/PhysRev.65.117)在 $s=\sinh(2K)>0$ 时可写为

$$
 p(K,0)=\tfrac12\log(2s)+\frac1{2\pi}\int_0^\pi
 \operatorname{arcosh}(s+s^{-1}-\cos q)\,dq .
 \tag{12}
$$

$K=0$ 时 $p(0,0)=\log2$。独立自旋下 $C_n=0$，矩级数恰好精确。发布的区间只用式 (5)、(9)，无需数值积分式 (12)。

### 3.2　逐次下降的上界

取 Fejér 多项式 $S_L(y)=(1-T_L(y))/(1-y)$，$S_L(1)=L^2$。有 $0\le S_L(y)\le L^2\le S_L(C)$。用式 (3) 的核乘 $1-S_L(y)/S_L(C)$，记其积分为 $\widetilde m_L$，相应压强近似为 $\widetilde U_L$。展开 $S_L=L+2\sum_{k=1}^{L-1}(L-k)T_k$ 得到可检验的公式

$$
 \widetilde m_L=
 \frac{\sum_{k=1}^{L-1}(L-k)(1+z^k)^2z^{L-1-k}m_k}
 {(1+z+\cdots+z^{L-1})^2}.
$$

由 $S_{2L}=2(1+T_L)S_L$，误差核在加倍时乘以一个介于 0 与 $\operatorname{sech}^2(LH)$ 之间的因子。从而 $p\le\widetilde U_{2L}\le\widetilde U_L$ 且 $\widetilde U_{2L}-p\le(1-\tanh(LH))/L$。初项 $\widetilde m_2=\tanh H$，得到逐项非负的修正

$$
 p=2K+\log(2\cosh H)-\sum_{j\ge1}(\widetilde U_{2^j}-\widetilde U_{2^{j+1}}).
$$

## 4　与 Li 等人附录 E 的二维结果对照

采用 Jinzheng Li、Yuqi Li、Yidi Qi、Hao-Yu Sun 的 [*An exact solution to the three-dimensional Ising model: the arithmetic construction*，作者仓库固定版本](https://github.com/DavetheSlayer/3d-ising-formalization-evidence/blob/7684b6cec54a9375f7e52d24d1ed847e0a1ce588/Ising-Galois.pdf)，正文第 74 至 77 页。附录 E 允许三个方向的耦合独立变化。先置 $K_3=0$，即 $y_3=1$，再取 $y_1=y_2=u$。由于不同平面独立，式 (E.10) 至 (E.13) 给出

$$
 C_n^{(3)}(u,u,1)=C_n^{(2)}(u,u)=C_n(u)=(1-u)^nD_n(u).
$$

只知道三维各向同性对角线 $C_n^{(3)}(u,u,u)$ 无法完成上述代入。下表的两列均指同一二维模型，约化场变量对应 $t=z$。只列双方均给出结果的项目。

| 共同问题 | Li 等人附录 E 的二维特例 | 本文 |
|---|---|---|
| 格点权重和变量 | (E.1)、(E.2) 的两个方向和 $\eta$ | 式 (1)，$\eta=z/(1+z)^2$ |
| 有限阶系数 | (E.4) 的周期格单点占用比 | 式 (6) 的正边界矩形差分，$G_k^{(2)}=M_k$ |
| 整系数与零点矩 | (E.5)、(E.6) 的 $C_n^{(2)}$ 和 $2C_n^{(2)}/4^n$ | 式 (4)、(7) 的 $C_n$ 和 $a_n$，逐阶相同 |
| 热力学极限压强 | (E.8) 的全正温、全实场级数 | 式 (4) 的相同级数和式 (8) 的另一种重构 |
| 前 $N$ 阶给出的统一误差界 | (E.8) 给 $0\le P_N-p\le 1/\sqrt N$ | 式 (9) 给 $0\le U_{N+1}-p\le 1/(N+1)$ |
| 零场压强 | (E.14) 至 (E.16) 对应 Onsager 积分 | 式 (12) 用同一值约束全场误差 |

**怎样理解误差差别。** 两种方法用等量的系数信息。前者截断 $x$ 的幂矩，后者先把磁化核替换为多项式再积分。$N=26$ 时，统一宽度上界分别约为 $0.196116$ 和 $0.037037$。两个近似值本身没有由此确定的大小次序。

例如 $u=1/2,\ z=1,\ N=26$，式 (5) 的区间为 $[0.52811598479701,0.72423211993521]$，式 (9) 的区间为 $[0.68811093126570,0.72514796830274]$。两者相交保留了后一个区间的下端点和前一个区间的上端点。非零场算例的矩级数列使用式 (5) 中含 $w^{N+1}$ 的推论。

## 5　自发磁化、剩余正测度与临界点

令 $\ell$ 为单位圆均匀概率测度，$m_0=m(K,0^+)$。正方晶格的 [Yang 自发磁化公式](https://doi.org/10.1103/PhysRev.85.808) 给出

$$
 K_c=\tfrac12\log(1+\sqrt2),\qquad
 m_0=\begin{cases}
 0 & K\le K_c,\\
 (1-\sinh^{-4}(2K))^{1/8} & K>K_c .
 \end{cases}
$$

本节的核心是 $\mu_K-m_0\ell\ge0$。它允许在整个圆上扣去一个已知的均匀分量，同时保留正矩结构。

### 5.1　固定模长的局部比值

在有限铁磁图上让活动度逐点变化，异号边权为 $e^{-2K_e}$。把多项式写成 $\Xi=P_i^++z_iP_i^-$，置 $R_i=P_i^-/P_i^+$。对 $j\ne i$，若 $|z_j|\le r_j\le1$，则

$$
 |R_i(\boldsymbol z)|\le R_i(\boldsymbol r).
 \tag{13}
$$

**证明。** 删去零耦合边，约掉无关分量。先说明闭圆盘上的分母问题。在连通图上，若至少一个变量严格在盘内，其余在闭盘，配分函数非零。按顶点数归纳，选严格在盘内的变量 $z_i$。固定 $i$ 为正会缩小所有邻点活动度，余图每个分量都含这样的邻点，故 $P_i^+\ne0$。先把其余变量取在开盘，多变量 Lee–Yang 定理给 $|R_i|\le1$，再用连续性取到闭盘，故 $1+z_iR_i\ne0$。单点情形直接成立。分量约去后的比值按连续延拓解释。

再按顶点数归纳式 (13)，同一顶点数按小于 1 的半径个数归纳。所有半径为 1 时，由自旋翻转得 $R_i(\boldsymbol1)=1$。选一个半径为 $s<1$ 的 $j\ne i$，固定其余复变量，写

$$
 R_i=A+\frac{V z_j}{1+D z_j}.
$$

将其余变量取实半径时的参数记为 $A_0,V_0,D_0$。$D$ 是固定 $i$ 为正后 $j$ 的条件比值，已含直接边的缩小因子。由较少顶点的归纳 $|D|\le D_0<1$。严格性来自固定正点到 $j$ 的正耦合路径，在实非负场下沿该路径磁化严格为正。这也可由展开每条边的 $1+\tanh K_e\,\sigma_i\sigma_j$ 看出，磁化分子含路径正项。

在 $|z_j|\le s$ 的像圆盘上，沿单位方向 $\omega$ 的最大投影为

$$
 \operatorname{Re}(\bar\omega A)+
 \frac{|V|s-\operatorname{Re}(\bar\omega V\bar D)s^2}{1-|D|^2s^2}.
$$

第二项是 $s/(1-|D|s)$ 与 $s/(1+|D|s)$ 的非负线性组合。令 $b=s/(1+D_0s)$，两项成为 $b/(1-(D_0\pm|D|)b)$，均为凸函数。对方向取上确界仍凸，实半径值 $A_0+V_0 b$ 则是仿射函数。只需验证 $s=0,1$。前者固定 $j$ 为正并删除该点，后者少一个严格半径，分别由两重归纳得到。

周期格取均匀 $z=re^{i\alpha}$，局部磁化为 $(1-zR_i)/(1+zR_i)$。由式 (13)，其实部介于实场磁化 $m(K,-\frac12\log r)$ 与其倒数之间，先在有限格成立，再取极限。该实部等于 $\mu_K$ 的 Poisson 积分。乘非负连续试验函数，沿 $\alpha$ 积分并令 $r\uparrow1$，得到

$$
 \mu_K\ge m_0\ell,\qquad
 m_0\ell\le\mu_K\le m_0^{-1}\ell\quad(K>K_c).
 \tag{14}
$$

### 5.2　剩余矩和磁化率

置 $s=|\sin(\theta/2)|$，以 $\nu$ 表示 $\mu_K-m_0\ell$ 在 $s$ 下的像测度。令 $\tau=\tanh H$。由于均匀分量在磁化中贡献常数 $m_0$，在 $\Phi$ 中贡献零，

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

磁化式先取 $H>0$。$A_j$ 的交替差分非负，因为每次取 $A_j-A_{j+1}$ 就在积分中乘一个 $s^2$。用单调收敛得

$$
 \chi_+=\lim_{H\downarrow0}\frac{m-m_0}{H}
 =\sum_{j\ge0} A_j=\int s^{-2}\,d\nu(s).
 \tag{16}
$$

等式允许无穷值。低温时它描述正场趋于零的纯相响应。若 $\chi_+<\infty$，由式 (15) 得 $m-m_0\le \chi_+ H$。将式 (11) 分成均匀与剩余两部分，前者可精确积分，后者为非负，得到

$$
 0\le U_L-p-m_0\frac{\log(1+z^L)}L
 \le \frac{\chi_+\log 2}{L^2}.
 \tag{17}
$$

即使不预设 $\chi_+$ 有限，右侧也可换成 $\int_H^\infty (m(K,h)-m_0)\operatorname{sech}^2(Lh)\,dh$。固定 $K$，令 $t=Lh$ 用控制收敛，此项为对 $H$ 一致的 $o(L^{-1})$。因此

$$
 m_0=\lim_{L\to\infty}\frac{L}{\log2}\big[U_L(K,0)-p(K,0)\big].
$$

### 5.3　临界阶数

[Camia、Garban 和 Newman](https://arxiv.org/abs/1205.6612) 给出临界磁化 $m(K_c,H)\asymp H^{1/15}$。这里 $\asymp$ 表示上下两边只差正的常数因子。代入式 (11) 积分得 $U_L-p=O(L^{-16/15})$，对全部实场一致。

对幂矩另有 $a_n\asymp n^{-8/15}$。证明时取 $\tau=r$，式 (3) 的核为 $r/[r^2+(1-r^2)s^2]$。在 $s\le r$ 上该核至少为 $1/(2r)$，故 $\nu([0,r])\le C r^{16/15}$。在 $s>Ar$ 上按二倍区间求和，上界为 $C' r^{1/15}A^{-14/15}$。把常数 $A$ 取足够大，剩余部分须承担至少一半的磁化，核至多为 $1/r$，因而 $\nu([0,Ar])\ge c' r^{16/15}$。在 $s\le n^{-1/2}$ 上取下界，其余按二倍区间用 $(1-s^2)^n\le e^{-ns^2}$ 取上界，得到矩的阶数。故在临界零场，式 (5) 的实际尾项为

$$
 P_N(K_c,0)-p(K_c,0)=\Theta(N^{-8/15}).
$$

这里的 $\Theta$ 只针对幂矩截断。切比雪夫重构的上界来自对磁化误差的积分。

## 6　固定低温下的两个渐近结果

这一节明确使用单侧展开条件。在固定 $K>K_c$ 假设

$$
 m(K,H)=m_0+\chi_+ H-c H^2+o(H^2),\quad 0<\chi_+<\infty,\quad c>0 .
 \tag{18}
$$

下文推导式 (18) 的后果。计算式 (9) 及随附区间不需要这一假设。

### 6.1　扣除均匀分量后的尾项

把 $s^{-2}d\nu$ 按 $y=s^2/(1-s^2)$ 推前为 $\gamma$。由式 (14)，低温没有端点原子。式 (15)、(16) 给出

$$
 \int\frac{\tau^2}{y+\tau^2}d\gamma(y)=
 \chi_+-\frac{m(K,\operatorname{arctanh}\tau)-m_0}{\tau}
 =c\tau+o(\tau).
$$

对 $\gamma_\epsilon(E)=\epsilon^{-1/2}\gamma(\epsilon E)$ 取 $\tau^2=\epsilon t$，可知 $\int(y+t)^{-1}d\gamma_\epsilon\to c/\sqrt t$。极限测度为 $c\,dy/(\pi\sqrt y)$。为说明唯一性，先以 $1/(1+y)$ 降权，再把 $r=1/(1+y)$ 推到 $[0,1]$。总质量有界，每个子极限对 $1/(1+(t-1)r)$ 的积分已知。在 $t=1$ 附近展开得到全部矩，故子极限相同。于是 $\gamma([0,Y])\sim 2c\sqrt Y/\pi$。

乘回 $s^2$ 并分部积分得 $\nu([0,s])\sim 2cs^3/(3\pi)$。在矩积分中令 $v=js^2$，结合指数上界，得到

$$
 A_j\sim\frac{c}{2\sqrt\pi}j^{-3/2},\qquad
 \sup_{H\ge0}(\Phi_N^{\rm rem}-\Phi)
 =\tfrac12\sum_{j>N}A_j/j\sim\frac{c}{6\sqrt\pi}N^{-3/2}.
 \tag{19}
$$

$\Phi_N^{\rm rem}$ 指式 (15) 的截断。最大值在 $H=0$ 达到。若保留均匀分量，利用 $\binom{2j}{j}/4^j\sim1/\sqrt{\pi j}$ 可得式 (4) 零场尾项首项为 $m_0/\sqrt{\pi N}$。

### 6.2　双重节点插值和零场校正

令 $D=2n+1$，$x=1-s^2$，$f_H(x)=-\log(1-wx)$。在 $x_j=\cos^2(j\pi/D)$，$1\le j\le n$，同时插值 $f_H$ 及其一阶导数，得至多 $2n-1$ 次多项式 $P_H$。定义

$$
 \Phi_n^{\rm I}=(1-m_0)\log(1+z)-\tfrac12\int P_H(x)\,d\nu(s),\qquad
 E_D(H)=2(\Phi_n^{\rm I}-\Phi).
$$

只需 $A_0,\ldots,A_{2n-1}$。记 $q(x)=U_{2n}^{\rm Cheb}(\sqrt x)/D$，其中 $U^{\rm Cheb}$ 是第二类切比雪夫多项式，零点正是上述节点。对 $1/(y-x)$，双重插值余项为 $q(x)^2/[q(y)^2(y-x)]$，相减后分子在 $x=y$ 消失且余项在每个节点有二重零。用 $f_H(x)=\int_{\cosh^2 H}^\infty[(y-x)^{-1}-y^{-1}]\,dy$ 得

$$
 E_D(H)=\int_H^\infty\frac{\sinh(2h)}{q(\cosh^2h)^2}
  \int\frac{q(1-s^2)^2}{\sinh^2h+s^2}\,d\nu(s)\,dh.
 \tag{20}
$$

因此 $0\le E_D(H)\le E_D(0)$。结合式 (12) 可算出 $E_D(0)$，给出所有实场的有限阶双边界。这一步只需要剩余测度非负。

在式 (18) 下有进一步校正。令 $t=Dh,\ v=Ds$，用 $q(1-s^2)=\sin(D\arcsin s)/(Ds)$ 和 $q(\cosh^2h)=\sinh(Dh)/(D\sinh h)$。测度 $D^3\nu(dv/D)$ 在有界区间上趋于 $(2c/\pi)v^2dv$，对应的积分核趋于

$$
 \frac{2t^3}{\sinh^2t}\frac{\sin^2v}{v^2(t^2+v^2)}.
$$

交换极限可由下述估计验证。第一因子在 $t\le1$ 时一致受 $C t$ 控制，在 $t\ge1$ 时受 $Ct^3e^{-2t/3}$ 控制。其余部分至多为 $C\min(1,v^{-2})/(t^2+v^2)$。对 $t$ 积分后，$v<1$ 处为 $O(1+|\log v|)$，$v\ge1$ 处为 $O(v^{-4})$。结合 $D^3\nu([0,v/D])\le C v^3$，两个尾部按二倍区间一致可控。用 $\int_0^\infty\sin^2v/(t^2+v^2)\,dv=\pi(1-e^{-2t})/(4t)$ 得

$$
 J(\lambda)=4\int_\lambda^\infty\frac{t^2}{e^{2t}-1}\,dt,\qquad
 \sup_{H\ge0}|D^3 E_D(H)-cJ(DH)|\longrightarrow0 .
$$

一致性来自尾积分关于下限的单调性和极限函数的连续性。由于 $J(0)=\zeta(3)$，可消去未知的 $c$，

$$
 \Phi_n^{\rm corr}(H)=\Phi_n^{\rm I}(H)-
 \frac{J(DH)}{\zeta(3)}[\Phi_n^{\rm I}(0)-\Phi(0)],\qquad
 \sup_{H\ge0}|\Phi_n^{\rm corr}-\Phi|=o(D^{-3}).
$$

最后一个结论描述渐近阶。有限阶证书使用式 (20) 的正余项。

## 7　关于解析形式的两项结果

本节研究表示方式。第 7.1 节的命题针对二元形式级数。第 7.2 节给出一个条件命题，说明如果得到满足指定算子方程的核，哪个标量等于压强。两者都不参与前面的数值区间计算。

### 7.1　混合微分关系的限制

令 $\mathcal U=u\partial_u,\ \mathcal Z=z\partial_z$。本节给出以下论证供独立审查。对任何有限的非负整数对集合 $E$，$\{\mathcal U^a\mathcal Z^b\Phi:(a,b)\in E\}$ 在 $\mathbb C(u,z)$ 上代数独立。可包括 $(0,0)$。

**最高面积附近的系数。** 写 $\Phi=\sum_{p\ge2}u^p F_p(z)$，本小节的 $p$ 是半周长指标。一个分量占 $r$ 列、$s$ 行时，半周长至少为 $r+s$，面积至多 $rs$。对数展开中的各分量按重数相加，故 $\deg F_p\le\lfloor p^2/4\rfloor$。由第 2 节的连通支撑论证，各系数均有有限计算式。

对每个固定的 $d\ge0$，当 $n$ 充分大时，

$$
 [z^{n^2-d}]F_{2n}(z)=[w^d]A(w),\qquad
 A(w)=\left(\sum_{j\in\mathbb Z}w^{j^2}\right)\prod_{\ell\ge1}(1-w^\ell)^{-4}.
 \tag{21}
$$

若有两个或更多分量，面积至多 $(n-1)^2+1$。若某行或列断开，包围盒边长和至多 $2n-1$，面积至多 $n^2-n$。故上述系数只来自取对数的线性项，包围盒为 $(n+j)\times(n-j)$。缺格数为 $d-j^2$。当缺格数小于两边时，存在整行和整列。以它们为轴，行列连续性使每个象限的缺格向外角闭合，恰为一个整数分拆。固定缺格数时，四角在足够大的盒子中互不相交，故得式 (21)。

**线性化。** 假设存在非零多项式关系 $P(u,z,\{Y_{ab}\})$，清分母并取关于 $Y$ 总次数最小的关系。把实际导数代入 $\partial P/\partial Y_{ab}$ 得 $Q_{ab}$，由最小性至少一个非零。令 $\nu=\min\operatorname{ord}_u Q_{ab}$，$B_{ab}=[u^\nu]Q_{ab}$。把 $\Phi$ 截至 $p-1$ 阶记为 $\Phi_{<p}$。在截断处展开关系，$p>\nu$ 时两个尾项相乘已超过 $p+\nu$ 阶，故

$$
 \sum_{a,b}B_{ab}(z)p^a\mathcal Z^b F_p(z)=
 -[u^{p+\nu}]P\big(u,z,\{\mathcal U^a\mathcal Z^b\Phi_{<p}\}\big).
$$

右侧各因子下标至多 $p-1$，下标和至多 $p+\nu$。由平方的凸性，右端关于 $z$ 的次数至多为 $O(1)+((p-1)^2+(\nu+1)^2)/4$。取 $p=2n$，置 $z=1/w$ 并乘 $w^{n^2}$。右侧每个固定 Laurent 系数最终为零，左侧由式 (21) 给出关于 $n$ 的多项式。每个系数在所有充分大的整数处为零，故有形式恒等式

$$
 \sum_{a,b}B_{ab}(w^{-1})(2n)^a(n^2-w\partial_w)^b A(w)=0 .
$$

取出现的最大 $b$，最高阶微分项的系数为 $(-1)^b\sum_a B_{ab}(w^{-1})(2n)^a$，不恒为零。可选定一个 $n$，得到 $A$ 的非零有理系数线性常微分方程。

**奇点矛盾。** 令 $\zeta$ 为奇数阶 $l$ 的原始单位根，$w=\zeta e^{-t}$。按模 $l$ 分组的高斯 Riemann 和给出

$$
 \sqrt t\sum_j w^{j^2}\longrightarrow
 \frac{\sqrt\pi}{l}\sum_{r=0}^{l-1}\zeta^{r^2}.
$$

有限和的模平方为 $l$，因为模奇数时 $(r,s)\mapsto(r-s,r+s)$ 可逆。展开乘积的对数，利用 $t|w|^k/[k(1-|w|^k)]\le1/k^2$ 逐项取极限，得到

$$
 t\log\left|\prod_{j\ge1}(1-w^j)^{-4}\right|
 \longrightarrow 4\sum_{l\mid k} k^{-2}>0.
$$

因此 $A$ 在无限多个单位根处沿半径发散。有理系数线性常微分方程只有有限个奇点，在普通点附近解可解析延拓，矛盾。

对任一固定超越参数，另一变量的代数常微分关系也可由此排除。若存在关系，清分母后有限个候选单项式的系数列线性相关。其有限子式是固定参数的有理系数多项式，因在超越值处消失而恒为零，便会给出二元关系。这个推论不自动覆盖代数参数，更不排除积分方程和含移位的表示。

### 7.2　单核方程怎样确定压强

取 $0<u<1$，$v=u^2z$，$c_*=\sqrt{u^{-1}-1}$，$\ell_s=(1,c_*s)^{\mathsf T}$，$a_s=v^{s/4}\ell_s$，$s=0,1$。在实 Hilbert 空间 $\mathcal H=L^2[0,1]$ 上把左右半区间分别识别为同一空间。设非零 Hilbert–Schmidt 核 $A$ 给出

$$
 J_*=\begin{pmatrix}0&0\\I&c_* I\end{pmatrix},\quad
 L_0=A,\quad L_1=A J_*,\qquad R=\binom{L_0}{L_1},
 \quad W=(R^*R)^{1/2},\quad Y=(RR^*)^{1/2}.
$$

令 $L(s)=\sum_i a_{s,i}L_i$。考察等式

$$
 \sum_{s=0}^1 a_sa_s^*\otimes L(s)^2=t(I_2\otimes W)Y,\qquad
 t=\frac{\sum_s\operatorname{Tr}L(s)^4}{\operatorname{Tr}W^4}>0 .
 \tag{22}
$$

若式 (22) 有解，则任何这样的解都给出 $p=2K+H+\log t$。这里唯一确定的是标量 $t$。

**推导。** 缩放到 $\operatorname{Tr}W^4=1$，记式 (22) 左端减右端为 $\mathcal E$，令 $\bar R$ 为两块 $L_i^*$ 的竖向叠放。用 $YR=RW$ 和循环迹可得

$$
 0=\operatorname{Tr}\bar R^*\mathcal E R
 =\tfrac t2\sum_i\|L_iW-WL_i^*\|_{\rm HS}^2.
$$

于是 $\sum_i L_iW^2L_i^*=W^4$，且 $(L_iL_i^*)^2\preceq L_iW^2L_i^*\preceq W^4$。开正平方根得 $L_iL_i^*\preceq W^2$。去掉公共零空间 $\ker W$ 后，$W$ 单射且像稠密。映射 $Wx\mapsto L_i^*x$ 为压缩，延拓并取伴随得 $L_i=WB_i$，其中 $L_iW=WL_i^*$ 保证 $B_i=B_i^*$。

极分解 $R=UW$ 给出等距 $U$，分块为 $U_i$。令 $B(s)=\sum_i a_{s,i}B_i$。消去左因子 $I_2\otimes W$，得到

$$
 M=\sum_s a_sa_s^*\otimes B(s)WB(s)=tUWU^*,\qquad
 F_i(B)=\sum_s a_{s,i}a_sa_s^*\otimes B(s).
$$

直接相乘得 $F_i(B)UW=M(e_i\otimes I)=tUB_iW$。对 $y\in\ker M=\ker U^*$，每个 $B(s)(a_s^*\otimes I)y$ 都为零，因此 $F_i(B)y=0$。这就给出 $F_i(B)=tUB_iU^*$。

将该变换迭代 $m$ 次，第零块范数为 $t^m\|B_0\|$。展开每次求和，利用 $\ell_s^*\ell_r=u^{-sr}$，所得算符是下列行转移矩阵的各项再张量乘末端 $B_0+c_*s_m B_1$，

$$
 \mathcal T_m=\sum_{s_1,\ldots,s_m}v^{\sum_j s_j}
 u^{-\sum_{j<m}s_js_{j+1}}\bigotimes_j\ell_{s_j}\ell_{s_j}^*,
 \qquad \Lambda_m=\|\mathcal T_m\|.
$$

$B_0\ne0$ 由 $L_0=A\ne0$ 得到。末位投影到单位向量 $(\sqrt{1-u},-\sqrt u)$ 只保留 $s_m=0$。上界用自伴末端的范数，因而

$$
 (1-u)\Lambda_{m-1}\|B_0\|\le t^m\|B_0\|
 \le\Lambda_m\max_s\|B_0+c_*s B_1\|.
$$

固定宽度向高度取极限，$\log\Lambda_m$ 是归一化条带每行的对数配分函数。条带拼接只多一条横键，$\Lambda_j\Lambda_m\le\Lambda_{j+m}\le u^{-1}\Lambda_j\Lambda_m$。故 $\Lambda_m^{1/m}\to e^\Phi$，两侧取 $m$ 次根即得结论。该论证以核解存在为前提，未提供求出全参数核的有限算法。

## 8　两份自旋给出的独立压强界

在 $V$ 点有限图上，用 $P$ 表示两份独立的相同自旋系统，用 $Q$ 表示两份独立系统的耦合分别改为 $K_e+\delta_e$ 和 $K_e-\delta_e$，其中 $|\delta_e|\le K_e$，两份场同为 $H$。记两份自旋为 $\sigma,\tau$，不一致点集为 $D$，其补集为 $A$。在 $D$ 内，若一条边两端的 $\sigma$ 相同，以概率 $1-e^{-4K_e}$ 独立开边，其他边关闭。开边连通块 $C$ 包含孤立点。令

$$
 q_C=2\sum_{i\in C,\ j\in A,\ i\sim j}\delta_{ij}\sigma_j,\qquad
 W_{\rm cl}=\prod_C\operatorname{sech}q_C.
$$

给定 $D$、一致点自旋和开边，块内符号相同。因为
$e^{2K_e\sigma_i\sigma_j}=e^{-2K_e}[1+(e^{4K_e}-1)\mathbf1_{\sigma_i=\sigma_j}]$，
$P$ 下各块符号独立等概率，$Q$ 下有额外因子 $\exp(\pm q_C)$。逐块求和得

$$
 \mathbb E_Q W_{\rm cl}=\frac{Z(K,H)^2}{Z(K+\delta,H)Z(K-\delta,H)}.
 \tag{23}
$$

对不依赖块符号的事件，等式左侧乘事件指标，右侧再乘它在 $P$ 下的概率。选横键 $\delta=K$、竖键 $\delta=-K$，两份参照系统各是一组独立直链，因而

$$
 p=p_1(2K,H)+\lim_{V\to\infty}\frac{\log\mathbb E_Q W_{\rm cl}}{2V}\le p_1(2K,H),\qquad
 p_1(J,H)=J+\log(\cosh H+\sqrt{\sinh^2H+e^{-4J}}).
$$

还可令每条向右、向上的键分别取 $\delta/K=(-1)^x,(-1)^y$，$(x,y)$ 是起点坐标。偶边环面上两份参照系统分成错开的四点方格，得到 $p\le p_\square=\tfrac14\log Z_\square(2K,H)$，方格只有四条边。保留每隔四行的一行中完全位于该行的全部开边块，记其中一行的乘积为 $W_0$。各选中行所需的两份方格变量及开边种子互不相交，故行长 $n$、行数为四的倍数时，

$$
 p_V\le p_\square+\frac1{8n}\log\mathbb E_Q W_0\le p_\square .
$$

进一步将八组横竖直线按方向和坐标模 4 分类。每组的乘积 $G_g$ 对单点块用 $\operatorname{sech}^4 q_C$，其余完整直线块用 $\operatorname{sech}^8 q_C$。单点出现两次，其余直线块一次。舍去转弯块并用 Hölder 不等式得 $\mathbb E_Q W_{\rm cl}\le\prod_g(\mathbb E_QG_g)^{1/8}$。转弯块的关联仍需计算。

### 8.1　限制块大小造成的误差

记 $m_i$ 为点 $i$ 所在块大小，一致点取零。令事件 $\mathcal A_M=\{\max_i m_i\le M\}$，$M\ge1$。把式 (23) 中的期望换成 $\mathbb E_Q[W_{\rm cl}\mathbf1_{\mathcal A_M}]$ 得到压强 $p_{M,V}=p_V+(2V)^{-1}\log P(\mathcal A_M)$。在各向同性正方格上，令 $d=16K/(1-e^{-16K})$，$K=0$ 取极限 1。则

$$
 0\le p_V-p_{M,V}
 \le\frac d{2V}\sum_i P(m_i>M)
 \le\frac{d\chi_V}{4(M+1)},\qquad
 \chi_V=V^{-1}\operatorname{Var}\Big(\sum_i\sigma_i\Big).
 \tag{24}
$$

固定两份自旋后，$\{m_i\le M\}$ 是独立开边变量的递减事件，交概率至少为概率之积。每个点的邻边全关概率至少为 $e^{-16K}$。对条件失败概率 $t_i$ 用割线界 $-\log(1-t_i)\le d t_i$，再用 Jensen 不等式得到第一步。第二步来自 $\sum_i m_i=\sum_C |C|^2$ 和 $\mathbb E_P\sum_C |C|^2=V\chi_V/2$，后者由两份总磁化之差的方差与独立块符号直接给出。

固定 $M$ 拼接两个矩形时，每条新增边对约束权重的乘数至多为 $e^{2K}$，强制该边关闭则至少为 $e^{-2K}$。故每格压强极限 $p_M$ 存在。对两个方向每隔 $r=\lfloor\sqrt M\rfloor$ 格强制切断开边，全部块至多 $r^2$ 个点，概率代价至多为每条切边 $4K$ 的负对数。由此得无需磁化率的全场界 $0\le p-p_M\le4K/r$。

## 9　数据、算法与核验

### 9.1　系数表

[系数程序](../src/coefficients.py) 把式 (1) 写成 $w_*^{|S|}v_*^{e(S)}$，其中 $w_*=u^2z,\ v_*=1/u$。逐列加入格点，每个横键使用矩阵 $\left(\begin{smallmatrix}1&1\\1&v_*\end{smallmatrix}\right)$，列内补齐竖键和点权。$a+b\le N+1$ 时面积不超过 $B_*=\lfloor(N+1)^2/4\rfloor$。用大于 $\max_{0\le j\le N}\binom{B_*}{j}v_*^{2j}$ 的二进制底数存储各阶权重，每个已占点最多承担两条正向键，逐列转移时不会向保留的高阶进位。

若 $\Xi=\sum b_j w_*^j$，则 $h_j=[w_*^j]w_*\partial_{w_*}\log\Xi$ 满足 $h_j=j b_j-\sum_{i=1}^{j-1}h_i b_{j-i}$。依次使用式 (6)、(4)、(7) 得到 $v_*^nD_n(1/v_*)$。在 $v_*=2,\ldots,N+3$ 上取值，前 $n+1$ 点作 Newton 插值，其余点复核。每列需要 $2^a$ 个状态，$N=26$ 时最大短边为 13。

### 9.2　区间端点的算术

[压强程序](../src/pressure.py) 对有理 $u,z$ 使用整数和有理数。积分核令 $x=t^L\in[0,1]$，逐项积分

$$
 \frac1{(1+x)^2}=\frac49\sum_{j=0}^{M-1}(j+1)\left(\frac{1-2x}{3}\right)^j+R_M,\qquad
 |R_M|\le\frac{1+2M/3}{3^M}.
$$

余项来自对比值 $1/3$ 的绝对尾和。式 (8) 中每个积分的误差至多为上述界乘 $z^k/k-z^{2L-k}/(2L-k)$。再以 $|k c_k|$ 加权求和。对数先提出 2 的整数次幂，余下 $1\le x\le2$。置 $b=(x-1)/(x+1)$，以 $2\sum_{j=0}^{M-1}b^{2j+1}/(2j+1)$ 计算 $\log x$，余项至多 $2b^{2M+1}/((2M+1)(1-b^2))$。同法计算 $\log 2$。默认 $M=42$。式 (5) 的 $1/\sqrt N$ 用整数平方根向上包围。最后把下端点向下、上端点向上保留 14 位小数。

### 9.3　复现命令

在仓库根目录运行，Python 3.9 或更高版本，只用标准库。

```sh
python -B src/pressure.py --u 1/2 --z 1/2 --order 26
python -B scripts/verify.py
python -B scripts/examples.py
python -B scripts/generate.py --order 26 --jobs 4
```

| 检验 | 范围及判定 |
|---|---|
| [系数重算](../scripts/generate.py) | 从矩形重新生成 1 至 26 阶，与 [D.csv](../data/D.csv) 的 377 个整数逐项比较 |
| [独立格点枚举](../scripts/verify.py) | $9\times9$ 环面上固定一负点，枚举至多四个负点的集合，乘 $81/j$ 恢复 $j$ 点总权，核对前四阶完整多项式 |
| 单点条件递推 | 21 个 $v_*$ 值，各核对 10 阶，共 210 个精确比较 |
| 单次整数提取 | 112 位一组，前 16 阶共 152 项，和插值法共用矩形转移 |
| 有限格磁化 | $3\times3$、$3\times4$、$4\times4$ 周期格，1,728 组切比雪夫界及 432 组 Fejér 界 |
| 剩余矩 | 12 个有理低温参数，对 $x^j(1-x)^k$、$j+k\le26$ 核对式 (14) 两侧，取八次幂消去根式，共 4,536 组 |
| 两份自旋 | 四点方格上穷举两份自旋及辅助边的 6 组有理权重，核对式 (23) |
| 压强区间 | 独立自旋 3 组对数区间，另用 3 组浮点中点求积与式 (12) 对照。[算例程序](../scripts/examples.py) 逐项复算 [12 对区间](../results/examples.csv) |

直接运行生成程序只做比较。使用 `--output` 加新文件名可另存数据。表中的有限检验用于核对实现，式 (12) 的浮点积分只作数值对照。第 5 至 8 节的无限阶推导需通过数学论证审查。

---

署名 **AKF-0**。本文及随附数据采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)，程序采用 [MIT](../LICENSE)。所引论文保留各自的权利。
