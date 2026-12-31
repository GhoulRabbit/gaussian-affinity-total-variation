# Verification notes

The Gaussian distance bounds and the first-moment inequalities have analytic proofs. The precise list of maximizing ranks in the equal-mean case also uses finite rational comparisons. The two programs below have different roles. This version includes no Lean formalization.

## Source statements and scope

* [Devroye, Mehrabian and Reddad, Theorem 1.1 and Proposition 2.2](https://arxiv.org/abs/1810.08693v7) treat equal means by covariance comparison and record the universal bounds $1-A\le\mathrm{TV}\le\sqrt{1-A^2}$. [Barabesi and Pratelli](https://doi.org/10.1016/j.spl.2024.110148) study refinements for centered pairs. Their [introduction](https://www.sciencedirect.com/science/article/abs/pii/S0167715224001172) identifies the comparison being refined. [Arbas, Ashtiani and Liaw, Theorem 1.8](https://arxiv.org/pdf/2303.04288v2#page=6) compare small total variation with changes in whitened parameters. Theorem 1.1 here fixes only affinity and allows both means and both covariance matrices to vary. Theorem 6.6 determines the optimal constants for the parameter of Devroye, Mehrabian and Reddad. Corollary 6.7 gives the optimal global constants after truncation for the parameter of Arbas, Ashtiani and Liaw. Its limiting constants concern vanishing parameter differences.
* [Kontorovich, Theorem 1](https://arxiv.org/abs/2604.03882v1) uses the distribution of the half log likelihood for product measures. [Kao, Theorem 2](https://github.com/koolkao/mo184460-hellinger-tv/blob/a8512a932eed771c5f2ae27f9816f08b12ca1f79/NOTE.md) gives $\mathrm{TV}\ge H$ under log concavity of the log-likelihood density. The extremal Gaussian example in Theorem 1.1 has a density with a logarithmic singularity in this coordinate.
* [Eriksson, Theorem 1.3 and question (3), p. 24](https://airr.science/papers/ARR-2026-3YM4JP3EP89N6A78/ARR-2026-3YM4JP3EP89N6A78-v1.pdf#page=24), also available in the [source at the checked revision](https://github.com/lluiseriksson/gamma-chaos-khintchine/blob/00ee03a6401eb85e422050d54613fd67b3a5b89a/paper/main.tex#L812), gives the sharp common-shape first absolute moment for $a\ge1/2$ and asks about $0<a<1/2$. In Theorem 7.1 here the ratio is normalized by the standard deviation. Multiplication by $\sqrt a$ recovers the constant for the Euclidean norm of the coefficients. This answers the first-moment question. The [companion work on upper moments](https://airr.science/papers/ARR-2026-19R9ENGD2X81HR2E/versions/v1/) concerns powers above two.
* [Galatan, Theorems 1.1 and 5.1](https://arxiv.org/abs/2612.29892v1) treats homogeneous Gaussian chaoses. Theorems 1.2 and 9.1 include the mixed linear and quadratic case. [Melbourne, Roysdon, Tang and Tkocz, Theorem 1](https://doi.org/10.1112/jlms.70461) gives the lower constant $1/\sqrt2$ for centered log-concave variables. Theorem 7.1 includes arbitrarily small positive gamma shapes.

## Proof checks

* The normalization is $H^2=1-\int\sqrt{pq}$, with total variation equal to half the integral of the absolute density difference. For equivalent measures under the geometric mean law the two exponential moments are both $e^k$. Theorem 1.1 yields the equal-prior testing errors. Section 6 treats the dimension-one minimum separately.
* Sections 2–5 distinguish integration on a level with a singular density from evaluation of a finite density there. Exponential shifts permit the required weighted moments. The two stationarity arguments use common identities on that level. The proof of the largest-scale comparison uses log concavity of a distribution function, which continues to hold below shape one.
* Proposition 6.2 handles a fixed list of unequal shapes by a separate monotonicity argument. Sections 7–8 distinguish normalization by variance from normalization by the second moment when the shift varies.
* Sections 9–11 identify the equality spaces for the vector result, the optimal coefficients at the normal endpoint, and the different orders of stability at the two lower endpoints. The proof near a centered product retains the logarithmic singularity of its density.
* Under the equal-mean restriction in Theorem 6.3, the condition for two distinct positive scales becomes a tilted beta mean equation. The derivative comparison excludes a local minimum of the overlap at any such pair. In Theorem 6.6 it is the largest relative covariance eigenvalue that determines the decisive shifted density. The argument covers covariance decreases as well as increases.

## Exact finite comparisons

Run the following with Python 3.8 or later, using only the standard library.

    python rank_certificate.py

[The certificate](rank_certificate.py) encloses the three rank values at $k=399/500$ in Proposition 6.4 and checks 62 neighboring comparisons at the rational values $k_m$ in Corollary 6.5. Every bound uses integers rounded outwards on a grid of step $10^{-55}$. The script uses the Machin formula for $\pi$, a positive series for the gamma distribution function and the explicit tail bounds described in the paper. The smallest certified margin exceeds $4.97\times10^{-10}$. The [output](rank_certificate.txt) gives the individual lower bounds, rounded down. A separate calculation with rational numbers checks the Taylor coefficients and both integral identities used in the large-rank argument. The certificate does not use floating-point arithmetic.

## Reproduction

Compile the self-contained source with XeLaTeX, Times New Roman and TeX Gyre Termes Math. Run the following twice or until cross-references have stabilized.

    xelatex -interaction=nonstopmode -halt-on-error paper.tex

The independent floating-point checks also use only the Python 3 standard library.

    python verify.py

The recorded output is [checks.txt](checks.txt). Floating-point arithmetic and quadrature are used throughout.

1. For 16 values of $k$ spanning the three maximizing regimes, the program integrates the opposite-correlation quadrant probabilities and compares them with the lower endpoint. It also checks 9,616 one-dimensional pairs by direct normal probabilities and locates the crossing of the two possible minima.
2. For 24 pairs involving both means and covariances, it computes the overlap from the characteristic function of the half log likelihood, using the Fourier transform of $e^{-|x|}$.
3. For 77 two-dimensional centered examples, angular integration of the Gaussian likelihood test checks both the fixed-affinity rank comparison and the constants for relative covariance.
4. For six pairs of distinct positive shapes, it integrates the density proportional to $x^{a-1}(x+t)^{b-1}e^{-x}$ in logarithmic coordinates at seven values of $t$. The resulting 42 integrals check the moment identity and the monotonicity used in Proposition 6.2 on this grid.
5. Univariate normal probabilities give the shifted-square minimum and test the two coefficients in Theorem 11.3. Conditional normal integration gives an independent check on the quartic and logarithmic costs in Theorem 11.2. Central, paired and noncentral examples check the three limiting coefficients from Theorem 10.1.
