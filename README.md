# Sharp total variation bounds at fixed Gaussian affinity and first moments of quadratic polynomials

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 31 December 2026

[Paper](https://ghoulrabbit.github.io/gaussian-affinity-total-variation/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/gaussian-affinity-total-variation/) · [Version 1.0](https://github.com/GhoulRabbit/gaussian-affinity-total-variation/tree/v1.0)

[VERIFICATION.md](VERIFICATION.md) · [checks.txt](checks.txt) · [rank_certificate.py](rank_certificate.py) · [rank_certificate.txt](rank_certificate.txt) · [verify.py](verify.py)

How much can the total variation of two Gaussian laws vary if we know only their Hellinger affinity? We determine the exact interval in every dimension, including its equality cases. The same level-set argument gives the sharp first absolute moment of every real Gaussian polynomial of degree at most two. It also answers [Eriksson's open question (3), p. 24](https://airr.science/papers/ARR-2026-3YM4JP3EP89N6A78/ARR-2026-3YM4JP3EP89N6A78-v1.pdf#page=24) on centered gamma sums of common shape $0<a<1/2$.

**中文原题**　已知两个高斯分布的 Hellinger 亲和度，允许均值和协方差同时变化，全变差距离最大和最小各是多少？实高斯二次多项式的一阶绝对矩与二阶矩平方根之比最小是多少？Eriksson 在预印本第 24 页第 3 问中提出，独立中心化 Gamma 变量之和的锐一阶矩公式在形状参数小于 $1/2$ 时是否仍成立？

**本稿结果**　若亲和度为 $A$，二维及以上全变差距离的最小值为 $2\arccos(A)/\pi$。最大值始终由一维高斯对达到。随着 $-\log A$ 增大，最优分布依次只改变均值、同时改变均值和方差、只改变方差。任意若另要求两个高斯分布均值相同，三维及以上的最大值依次由秩为 $n,n-1,\ldots,3,1$ 的协方差变化取得，恰好跳过秩二。文中也求出 Devroye、Mehrabian 和 Reddad 相对协方差估计的最优两常数。实高斯二次多项式的一阶矩比值下界是 $0.549426226\ldots$，均值为零时的最优下界是 $2/\pi$。Gamma 一阶矩公式对所有正形状都成立，允许形状各异和非中心参数。文中还给出全部等号情形及高斯多项式的无维数稳定性估计。

## Gaussian distances and testing errors

Let $A=\int\sqrt{pq}=e^{-k}$, $H=\sqrt{1-A}$ and $\mathrm{TV}=\tfrac12\int|p-q|$. For $0<A<1$ and dimension at least two, [Theorem 1.1](paper.pdf#page=2) gives the full range

$$
\frac{2}{\pi}\arccos A\le\mathrm{TV}\le U(k,c_k).
$$

The lower endpoint is attained by centered bivariate normals with unit marginal variances and correlations $\pm\sqrt{1-A^2}$. The upper endpoint has three regimes.

| Bhattacharyya distance | Maximizing Gaussian pair |
| --- | --- |
| $0<k\le1/2$ | Equal variances, means $\pm\sqrt{2k}$ at unit variance. The maximum is $\operatorname{erf}(\sqrt k)$. |
| $1/2<k<k_0$ | A unique simultaneous mean and variance change given by equations (1.1)–(1.3) and Theorem 1.1. |
| $k\ge k_0$ | Equal means, one variance changed. |

Here $k_0=-\tfrac14\log(1-z_0^2)=1.1470549\ldots$, where $0<z_0<1$ solves $\operatorname{arctanh}(z_0)=3z_0$. The descriptions allow interchanging the laws, common invertible affine changes and identical independent coordinates. In one dimension the maximum is unchanged. The minimum is the smaller of the pure mean and pure variance values, which cross once at $k=0.7883184\ldots$.

The minimum testing error for equal priors is $(1-\mathrm{TV})/2$. [Corollary 6.1](paper.pdf#page=20) gives the best two linear bounds

$$
\frac{2\sqrt2}{\pi}H\le\mathrm{TV}\le\frac{2}{\sqrt\pi}H .
$$

## Equal means and relative covariance

For equal means the maximum at a fixed affinity is attained by an isotropic variance change on a subspace. [Theorem 6.3](paper.pdf#page=24) gives the exact finite maximum over its rank. [Proposition 6.4](paper.pdf#page=26) proves that each pair of ranks exchanges order once. In dimension $n\ge3$ the maximizing ranks as $k$ increases are exactly $n,n-1,\ldots,3,1$. [Corollary 6.5](paper.pdf#page=27) proves this order using analytic estimates for large ranks and [certified rational comparisons](rank_certificate.py) for the finite remainder.

Let $s$ be the Frobenius norm of $\Sigma_1^{-1/2}\Sigma_2\Sigma_1^{-1/2}-I$. For positive definite covariance matrices and equal means, [Theorem 6.6](paper.pdf#page=29) gives

$
C_*\min(1,s)\le \mathrm{TV}\le\min(1,s),\qquad
C_*=2\big[\Phi(\sqrt{2\log2})-\Phi(\sqrt{\log2})\big]=0.16606407498\ldots .
$

Both constants are optimal. Lower equality for distinct laws occurs exactly when one variance is doubled and the rest are unchanged after whitening. [Devroye, Mehrabian and Reddad, Theorem 1.1](https://arxiv.org/pdf/1810.08693v7#page=2) gave the constants $1/100$ and $3/2$.

For arbitrary means replace $s$ by the maximum $\Delta$ of $s$ and the Euclidean norm of the whitened mean difference. [Corollary 6.7](paper.pdf#page=32) gives the same optimal global constants for this truncated comparison and the optimal limiting ratios $1/(\sqrt 2\,\pi)$ and $\sqrt{3/\pi}/2$ as $\Delta\to0$.

## First absolute moments

For any nonzero real polynomial $P$ of degree at most two in independent standard normal variables, [Theorem 1.2](paper.pdf#page=4) gives

$$
\frac{\mathbb E|P|}{\|P\|_2}\ge 0.549426226\ldots .
$$

Equality holds exactly for multiples of $X^2-0.230261747\ldots$ with $X$ a standard Gaussian linear form. Equation (1.5) defines both constants exactly. When $\mathbb E P=0$, the sharp interval in dimension at least two is $[2/\pi,\sqrt{2/\pi}]$. Independent products $XY$ minimize the ratio and linear forms maximize it.

[Section 9](paper.pdf#page=39) treats Hilbert-valued polynomials. [Sections 10–11](paper.pdf#page=40) give sharp stability estimates. For example, at the centered minimum, the deficit at distance $r$ from the normalized products can be as small as $r^4/(6\pi)$ or as large as $r^2\log(1/r)/\pi$ to leading order.

## Gamma sums and the common proof

For independent gamma variables $G_i$ of shape $a>0$ and rate one, [Theorem 7.1](paper.pdf#page=33) proves

$$
\mathbb E\left|\sum_i t_i(G_i-a)\right|
\ge \sqrt{\frac{2}{\pi}}\frac{\Gamma(a+1/2)}{\Gamma(a)}
\left(\sum_i t_i^2\right)^{1/2}.
$$

The nonzero equality cases have exactly two opposite coefficients. [Eriksson's Theorem 1.3](https://airr.science/papers/ARR-2026-3YM4JP3EP89N6A78/versions/v1/) covers $a\ge1/2$. Our result extends through $0<a<1/2$. It also determines the optimal constants for different positive shapes, arbitrary noncentralities and independent normal terms. The two smallest available shapes determine the centered minimum. [Theorem 8.1](paper.pdf#page=35) solves the problem with a free constant term.

Under the normalized geometric mean of the two Gaussian densities, the half log likelihood $Y$ is a quadratic polynomial and $1-\mathrm{TV}=A\mathbb E e^{-|Y|}$. Varying the coefficients at fixed affinity gives moment identities on $Y=0$. The same identities arise in the first absolute moment problem. The proof uses them to classify the possible scales and shifts. [Theorem 3.1](paper.pdf#page=11) gives the resulting bounds for exponential tilts of noncentral gamma sums with any positive lower bound on the shapes. [Proposition 6.2](paper.pdf#page=22) gives the sharper lower endpoint for a fixed list with different two smallest shapes.

## 给定 Hellinger 亲和度时高斯分布的全变差锐界与二次多项式的一阶绝对矩

记亲和度为 A。二维及以上高斯对的全变差距离最小值为 2 arccos(A)/π，最大值始终由一维高斯对达到。随着 −log A 增大，最大值依次由只改变均值、均值方差同时改变、只改变方差三种情形取得。若两分布均值相同，三维及以上的最优协方差变化秩依次为 n、n−1、…、3、1，恰好跳过秩二。Devroye、Mehrabian 和 Reddad 的相对协方差估计中，两端最优常数为 0.16606407498… 和 1。实高斯二次多项式的一阶绝对矩与二阶矩平方根之比最小为 0.549426226…，恰由一个标准高斯的平方减去 0.230261747… 及其非零倍数取到。均值为零时的最优下界为 2/π。Eriksson 在第 24 页第 3 问中提出的 Gamma 一阶矩公式对 0 &lt; a &lt; 1/2 全部成立，文中还求出形状不同和允许非中心参数时的锐界。

## Citation

Zirun Nie. Sharp total variation bounds at fixed Gaussian affinity and first moments of quadratic polynomials. Preprint, version 1.0, 31 December 2026. https://github.com/GhoulRabbit/gaussian-affinity-total-variation/tree/v1.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

~~~bibtex
@unpublished{Nie2026GaussianAffinity,
  author = {Nie, Zirun},
  title = {Sharp total variation bounds at fixed {Gaussian} affinity and first moments of quadratic polynomials},
  year = {2026},
  note = {Preprint, version 1.0, 31 December 2026},
  url = {https://github.com/GhoulRabbit/gaussian-affinity-total-variation/tree/v1.0}
}
~~~
