# Entropy and weighted counts of the finite Wilson matrix

**Jason Gray and Nick Etz**

OpenAI Codex assisted with proof development and numerical tests. Use [Wilson rank §§1 and 8](Wilson-rank.md#1-the-bound) on the original funded tori. The error estimates are at fixed physical side $L$ as the mesh $a$ goes to zero. Retain the order of limits of [Wilson bins](Wilson-bins.md#1-a-polynomial-upper-bound-on-any-positive-fraction-suffices).

## 1. Entropy and energy

Let $M=L/a$ be the temporal site period, $A=M^3$, $K$ the transfer and $T=K/\|K\|_{\rm op}$. Use the positive eigenvalues $e^{-aE_i}$ of $T$ and write
$$
       Z=\operatorname{Tr}T^M,\qquad p_i=e^{-LE_i}/Z,
       \qquad s_i=-\log p_i=\log Z+LE_i .
$$
Sort in decreasing order of probability. The mean of $s_i$ is the full thermal entropy. Let $G$ be the Gram matrix of the nonnegative half-cell functions of [Wilson rank (11)](Wilson-rank.md#8-using-the-gauge-freedom-on-the-middle-wall). Take $r=2$, $d=M/2$ so $d$ is even. Denote the ordered eigenvalues of $G^2/\operatorname{Tr}G^2$ by $q_i$. Pad both sequences with zeroes as necessary. For all $0<\sigma<2/5$,
$$
 \begin{split}
       \log\dim G &\le H_b=C A(\log\log b)^4/(\log b)^3,\\
       \sum_i(\sqrt{p_i}-\sqrt{q_i})^2 &\le C_\sigma a^{2\sigma},
       \qquad
       \sum_{i>\dim G}p_i \le C_\sigma a^{2\sigma}.                 \tag{1}
 \end{split}
$$
Here $\dim G$ is the matrix size including redundant columns and $b=\widehat\beta_N\asymp\beta$. We use $C_G$ in the conventional sense of a constant depending only on the gauge group and representation.

For comparison, write $D_b=C_G A\beta^{-3/16}$ from [Wilson strips (1) and (5)](Wilson-strips.md#4-uniform-trace-control-through-restoration-even-for-an-arbitrary-interior). This is smaller than $H_b$ for sufficiently large $b$. For each fixed $1\le k<\infty$ the original law satisfies
$$
    0\le\log Z\le S(p)=\log Z+L\mathbb E_p E_i
            \le \|s_i\|_{L^k(p)}\le 2D_b+C_k.                   \tag{2}
$$
Thus the full Shannon entropy, the mean physical energy times $L$, the logarithm of the Perron-normalized trace, and the paired-volume defect $2\log Z-\log\operatorname{Tr}T^{2M}$ are $o(A)$. This is an upper bound after division by the **microscopic** area. The right side of (2) still diverges at fixed physical side. Estimate (1) adds the positive factorization built by a local replacement, with one channel list per box and one integration rule per wall link.

**Proof.** With $r=2$ the normalized powers $K^{M/2}/\|K^{M/2}\|_2$ and $W_*/\|W_*\|_2$ are positive Hilbert–Schmidt operators. Their decreasing eigenvalues are $\sqrt{p_i}$ and $\sqrt{q_i}$, since the nonzero eigenvalues of a Gram operator are those of its Gram matrix with multiplicity. The Hilbert–Schmidt distance dominates the Euclidean distance of the decreasing eigenvalues, by the trace rearrangement inequality or its finite-rank truncations. Integrating the length proves (1). In particular $\|p-q\|_1=O(a^\sigma)$, and for any fixed $c>0$ the total $p$-mass of indices with $q_i=0$ or $|\log p_i-\log q_i|>c$ is at most $C_\sigma a^{2\sigma}/(1-e^{-c/2})^2$. The same bound holds with $p,q$ exchanged.

On the original torus $\sum_i\sqrt{p_i}\le \operatorname{Tr}T^{M/2}\le e^{D_b}$. The same bound holds for $q$ with a common increased constant. In fact $W_*$ has a nonnegative positive semidefinite interior by [the middle-wall construction](Wilson-rank.md#4-a-finite-positive-kernel-including-the-middle-walls). Its two full buffers each have $M/4-O((\log b)^3)$ layers and meet the hypothesis of Wilson strips (5), since the coupling grows logarithmically in $1/a$. Thus
$$
 \sum_i\sqrt{q_i}=\operatorname{Tr}W_*/\|W_*\|_2
          \le\operatorname{Tr}W_*/\|W_*\|_{\rm op}\le e^{D_b}.
$$
For either law the probability that the negative log probability is greater than $2D_b+t$ is consequently at most $e^{-t/2}$ for $t\ge0$. This proves (2). The paired defect is $-\log\sum_i p_i^2\le S(p)$ by Jensen. Also
$$
               |S(p)-S(q)|\le C_\sigma a^\sigma(1+D_b).
$$
Indeed the absolute derivative of $-x^2\log x^2$ on $[0,1]$ is bounded by $4x(1-\log x)$, increasing there. Apply this to the square roots, then use Cauchy–Schwarz, (1) and the two second-moment bounds.

For example, if $d_i$ counts all destinations in $[E_i+u,E_i+v]$ as in [Wilson polynomial](Wilson-polynomial.md#1-any-polynomial-on-a-positive-thermal-fraction), each has probability at least $p_i e^{-Lv}$. Hence $\|\log\max(1,d_i)\|_{L^k(p)}\le Lv+2D_b+C_k$. This controls the logarithm of the unweighted count. The weighted count below has a different normalization.

## 2. A smaller list of nonnegative columns

We can keep only
$$
                  n=\left\lceil a^{-2\sigma}e^{2D_b}\right\rceil           \tag{3}
$$
whole channels, with new positive weights, and retain the square-root error and tail bound in (1), with a new constant and with $n$ in the tail. The shorter list may correlate the choices on different walls. Its construction requires inner products of the original half-cell functions. It need not factor into separate local lists.

Indeed write $W_*=\sum_j f_j\otimes f_j$. Discard zero columns and sample with probability $\|f_j\|^2/\operatorname{Tr}W_*$. Average $n$ independent copies of
$$
          B_j=\operatorname{Tr}(W_*)\,(f_j\otimes f_j)/\|f_j\|^2 .
$$
They have mean $W_*$ and constant Hilbert–Schmidt norm $\operatorname{Tr}W_*$. The expected squared error of their mean, relative to $\|W_*\|_2^2$, is at most $e^{2D_b}/n$. Some choice attains this bound. One can choose successively a column minimizing the remaining conditional expectation of squared error. This uses just the original Gram entries since the inner products of the dyads are squares of Gram entries. Normalizing increases the norm error by at most a factor two. The straight segment from $W_*$ to the selected average stays positive with nonnegative kernel and has length $O(a^\sigma)$ after normalization, since every point is within $a^\sigma\|W_*\|_2$ of the start. Concatenate with [Wilson rank (2)](Wilson-rank.md#1-the-bound).

For comparison the same sampling argument on the continuous middle slice of an ordinary half period gives a similar global size with the pressure bound alone. The construction here uses a finite input list and retains the explicit local box replacements in every selected column. In [Rims, Theorems 1 and 7](../../intrinsic-eidetic-renormalization/Rims.md#internal) at `d868d5e2e`, exact recovery from nested positive Potts gates uses every seam variable and stability constants depending on tile shape. Here the allowed error comes from the physical buffers, and the comparison is in thermal probability.

## 3. A two-way test for the weighted count

Take $q$ either from the full Gram matrix or from the smaller list in §2. For a probability list $p$ let $s_i(p)=-\log p_i$ on its positive indices. Define for any set $J$ of integers
$$
 \begin{split}
   \mu_p(J)&=\sum_{i:\lfloor s_i(p)\rfloor\in J}p_i,\\
   C_p(J;x,y)&=\sum_{k\in J}e^{-k}\#
          \{i:k+x\le s_i(p)\le k+1+y\}.
 \end{split}                                                        \tag{4}
$$
Only positive probabilities are used. For the true thermal list and $x=Lu$, $y=Lv$ this price bounds the Wilson count on the selected unit bins. Indeed use the disjoint source intervals $[k,k+1)$ in $s=\log Z+LE$, intersected with the energy half-line. Omit empty bins. Their Wilson weights are at most $e^{-k}$ and the destination windows lie in the displayed closed intervals. Neither the calculation of (4) on the finite matrix nor the selection of bins in its coordinates needs $Z$.

Put $J^+=J+\{-1,0,1\}$. If $\Delta^2=\sum_i(\sqrt{p_i}-\sqrt{q_i})^2$, then for $x<y$
$$
 \begin{split}
   \mu_p(J^+)&\ge \mu_q(J)-\Delta-C\Delta^2,\\
   C_p(J^+;x,y)&\le (1+e+e^{-1}) C_q(J;x-2,y+2)
                                  + C e^y\Delta^2 .               \tag{5}
 \end{split}
$$
The inequalities hold with either ordering of the two lists. In particular the cost for losing destination states contains **no** dimension or multiplicity factor.

**Proof.** Match indices where both probabilities are positive and $|s_i(p)-s_i(q)|\le1$. The unmatched mass in either law is at most $\Delta^2/(1-e^{-1/2})^2$, as in §1. The total variation is at most $\Delta$. This proves the first line. For each $k'\in J^+$ choose any $k\in J$ within one. Every matched destination charged to $k'$ in the first price is charged to this $k$ in the enlarged second price, and the total weight of possible $k'$ at that $k$ is at most $(1+e+e^{-1})e^{-k}$. For an unmatched positive $p_i$ sum the geometric series over all $k'\ge s_i(p)-1-y$. It is at most $e^{1+y}p_i/(1-e^{-1})$. This proves (5).

**Theorem.** On the same compatible sequences as in Wilson bins the following existence statements are equivalent. One may shrink the open transition interval by arbitrarily small fixed margins in making the transfer.

* There are disjoint bounded source bins retaining a limiting lower fraction at least $\delta>0$ in the true law, with weighted Wilson count bounded by a polynomial in $L$ for some $0<u<v$.
* There are sets $J$ retaining that fraction in the finite law, with $C_q(J;Lu,Lv)$ bounded by a polynomial in $L$ for some $0<u<v$.

In either case the conclusion of [Wilson bins (1)](Wilson-bins.md#1-a-polynomial-upper-bound-on-any-positive-fraction-suffices) holds for the given $v$, taking $n$ with $3n$ greater than the degree. In particular a fraction at least $\delta$ of the characters has gap at least $v/n$.

In the second-to-first direction apply (5) to a smaller window. The fixed margins times $L$ eventually exceed two. For each fixed $L$, $e^{Lv}\Delta^2$ vanishes in mesh removal by (1). Apply the bin theorem and increase the smaller upper endpoint to $v$. In the other direction map each retained row to its unit interval in $s(p)$, and take the union of these indices $k$. For the rows in one original bin with infimum $b_B$ in energy, the geometric sum of $e^{-k}$ is at most $e\,e^{-L b_B}/(Z(1-e^{-1}))$. For each such $k$ use one retained row in it to see that the entire destination window of (4) for the smaller interval, even enlarged by two on both ends, lies in the original sum of intervals $B+[u,v]$ in physical units for sufficiently large $L$. Indeed at most one unit is lost within the row bin in addition to those two. Sum over original bins, allowing repetitions. Apply (5) with the roles reversed. This proves the equivalence even for arbitrary deletion within the original source bins.

A convenient scalar optimization uses the ratios of the summands in (4) to their source bin masses, keeping only bins of positive mass. Existence of such a polynomial cost on a positive fraction is equivalent to a polynomial upper bound on those ratios on a positive fraction. One direction is summation, the other is Markov with, for instance, half the retained fraction. A polynomial estimate on this ratio at thermal quantiles of the finite matrix would suffice. The unconditional bound obtained by charging every destination geometrically is $C e^{Lv}$, exponential in physical side. We have no polynomial upper bound through the two limits.

[Checks](checks/check_wilson_rank.py) include distinct laws with different supports, bins near integer boundaries, and the conditional selection of columns.
