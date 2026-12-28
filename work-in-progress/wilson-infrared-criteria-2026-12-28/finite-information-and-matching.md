# Finite Wilson tests: independent algebraic ingredients

**Jason Gray and Nick Etz.** Scoped verbatim excerpts of the specified finite inequalities at Math revision `403863fbc8fa66d3530b5ccf84a6ad2e728fe927`. These inequalities do not use any ultraviolet twist comparison, hierarchy approximation or continuum spectral visibility statement. The manuscript sections to which they were applied are not exported in this edition.

Source: Wilson-signs.md, §2 (blob f6419764b73381bb87f88ba547ac1a51a94b6f90).

## 2. A binary information inequality

Suppose $N$ pairs of signs $(U_i,V_i)$ satisfy
$$
 \mathbb E U_i V_i\ge r>0,\qquad
    \left|\mathbb E\prod_{i\in D}U_i\right|,
    \left|\mathbb E\prod_{i\in D}V_i\right|\le \eta^{|D|}
                          \quad\text{for every subset }D .
$$
For $0\le t\le1/2$, the positive test $\prod_i(1+t U_i V_i)$ has expectation at most $(1+t\eta^2)^N$ under the product of the two **vector** marginals, by expanding in subsets. Under the joint law its expected log is at least $N(tr-t^2)$ by $\log(1+x)\ge x-x^2$ on $[-1/2,1/2]$. Relative entropy therefore gives
$$
             I(U;V)\ge N(r-\eta^2)_+^2/4                         \tag{3}
$$
by taking $t=(r-\eta^2)_+/2$. The same proof works directly for readings of modulus at most one. Alternatively turn them into signs with the prescribed conditional means and independent private randomness.



Source: Wilson-signs.md, §6, finite-kernel statement and proof (same blob). Assume the stated positive contraction has a nonnegative integral kernel with finite heat trace; all pairs are on the same periodic law.

## 6. An unconditional upper bound in the same experiment

There is also a direct upper estimate on the original pairs, at every mesh, with no entropy of microscopic configurations. Let $K_t(x,y)$ denote the integral kernel of $e^{-tH}$ in Perron units, $Z(t)=\operatorname{Tr}e^{-tH}$ and $W(t)=\log Z(t)$. Then
$$
                       I(B_j;B_k)\le 2W(s)-W(L).                  \tag{8}
$$
In fact (8) bounds the log of the least pointwise product majorant mass of the joint law. Its density is
$$
  Z(L)^{-1} K_{2j}(x,z) K_s(x,y) K_s(z,w) K_{L-2k}(y,w).
$$
The factors are nonnegative and $K_s$ is positive as an operator. Hence each crossing kernel is bounded above by the product of $b(x)=K_s(x,x)^{1/2}$ at its endpoints. This majorizes the joint law by the product of the two nonnegative functions
$$
               b(x)K_{2j}(x,z)b(z),\qquad b(y)K_{L-2k}(y,w)b(w)
$$
divided by $Z(L)$. Each function has integral at most $\|b\|_2^2=Z(s)$ by contraction. Normalize both and use the relative entropy against this product probability as an upper bound for mutual information. The same proof gives the log-likelihood tail
$$
     \Pr\!\left(\log\frac{dP_{B_j,B_k}}{d(P_{B_j}P_{B_k})}>
                         2W(s)-W(L)+2t\right)\le 2e^{-t}
$$
since the two ratios of the comparison marginals to the actual marginals each have expectation at most one.



Source: Wilson-matching.md, §3 (blob 71710449d48778cb087aa0eb88009b85f2d6d2be). Here take an edge set of pairs \(i,j\), thermal weights \(\pi_i=\lambda_i^M/Z\), \(h=(M-4s)/2\), and \(\mathcal B(q)=Z^{-1}\|T^{h/2}A(q)\|_4^4\). No asserted bound on this fourth moment is used.

## 3. Why disjoint matching is necessary

Put $A'=A(q)$ for this section and
$$
     W(q)=Z^{-1}\sum_{i\to j}\lambda_i^{M-2s}|A'_{ij}|^2 .
$$

**Lemma 3.** At finite cutoff,
$$
                W(q)\le\sqrt{2m(q)\mathcal B(q)} .               \tag{4}
$$

*Proof.* Form $R=Z^{-1/4}T^{h/2}A'$ and $x_{ij}=|R_{ij}|^2$. Write $r_i,c_j$ for the full row and column sums of $x$. Then
$$
 W(q)=\sum_{i\to j}\sqrt{\pi_i}\,x_{ij},\qquad
 \sum_i r_i^2,\ \sum_j c_j^2\ \le \|R\|_4^4=\mathcal B(q).
$$
The first identity uses $M/2+h=M-2s$. The inequalities retain only the diagonals in the squared Hilbert–Schmidt norms of $RR^*$ and $R^*R$.

On the edges, $x_{ij}/\max(r_i,c_j)$, taken as zero at zero denominator, is a fractional matching. Its $\pi_i$-weighted sum is at most $m(q)$. Indeed every finite restriction is doubly substochastic, hence a mixture of partial permutations on its support by padding and Birkhoff's theorem. Exhaust the graph by finite restrictions. Cauchy–Schwarz now gives
$$
 W(q)^2\le m(q)\sum_{i\to j} x_{ij}\max(r_i,c_j)
       \le m(q)\left(\sum_i r_i^2+\sum_j c_j^2\right).
$$
This proves (4) for any subgraph, with the full fourth moment unchanged. $\square$


