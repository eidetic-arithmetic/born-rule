# When every mixed map has image a line

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Ranks from list probabilities](2026-12-26-ranks.md#the-certificate-and-the-representation) · [Existence with an invertible mixed map](2026-12-26-noncentral-existence.md#the-decision) · [Example checks](check_rank_one_lines.py)

## Which laws exist

Let $K$ be a number field, $M=K^n$ with $n\ge2$, and let the integer lattice $\Lambda$ span $M$ over $\mathbb Q$. Use the [list axioms](2026-12-26-all-paired.md#the-gate-and-the-criterion) and the gate
$$
 (x,y)\longmapsto
        \big((D_i(x+y),D_i(x-y))_{1\le i\le m},Ux,Uy\big)
$$
where $U,D_i$ are $K$-linear and preserve $\Lambda$. Suppose

* $U$ is nonsingular with no eigenvalues of complex modulus one on $M_{\mathbb R}$,
* each $D_i=u_i\ell_i$ has rank one over $K$, with $u_i$ a column and $\ell_i$ a row,
* the unital **rational** algebra of all the letters is $\operatorname{End}_K(M)$.

Zero mixed maps may be discarded. The hypothesis on the algebra makes $M$ simple. For example the theorem covers any rationally irreducible family in rational dimension at least two with nonsingular hyperbolic return, at least one nonzero mixed map and all mixed maps of rational rank at most one. Indeed in that case the words on a nonzero image vector span $M$ and the rows obtained from its defining functional by words span the dual. Their outer products belong to the algebra.

**Theorem.** Existence on all lists is decidable. It holds exactly when at least one of the following tests passes. If a law exists there are at least two, distinguished on two labels.

1. At one finite place of $K$, $U$ has unit determinant and every word involving a mixed letter is nilpotent on reduction on a stable local lattice.
2. At one embedding $\tau:K\to\mathbb C$ all eigenvalues of $\tau(U)$ have modulus strictly below one. There are real $w_i>0$ with the following property. Put
   $$
       H(x)=2\sum_{j\ge0}\sum_i w_i|\tau(\ell_i U^j x)|^2,\qquad
                        b_i=w_i-H(u_i).                             \tag{1}
   $$
   Require
   $$
      b_i\ge0,\qquad b_i=|\tau(c)|^2 b_l
       \quad\text{whenever } U^k u_i=c u_l,\quad
                         k\ge0,\ c\in K^\times.                    \tag{2}
   $$

The second test allows a **strict** surplus on a line that never returns. For every passing choice of weights one can use an nonnegative score on the labels whose sum is conserved. Its quadratic part spends $H(x)$ on the possible *first* mixed choices, and the surplus survives indefinitely along the pure orbit. Even one mixed map can give a law with no conserved nonzero positive semidefinite form, no passing finite place and **all** the probability on eventually pure paths.

## Sufficiency and the finite tests

The finite-place test gives the [maximum rule](2026-12-26-noncentral-existence.md#sufficiency-and-finiteness). Let $A=\mathbb Z[U,D_1,\ldots,D_m]$ with identity, and let $I$ be the ideal spanned by words with at least one mixed letter. By simplicity of the rational algebra, $I$ contains $d A$ for a computable positive integer $d$. Use a nonzero mixed letter to generate the rational ideal and clear denominators in a word expression for $1$. Thus a finite place can pass only over $p\mid d$, since powers of the identity would otherwise belong to the span of arbitrarily long mixed products on reduction. Check the finite semigroup with the mixed-use bit as in the cited test.

For the second test the columns $U^j u_i$ span $M$ over $K$, and the rows $\ell_i U^j$ span its dual, already with $0\le j<n$. Indeed the column span is nonzero and invariant, and the row annihilator is proper and invariant. This also proves positive definiteness of (1) on $\tau(M)$.

For nonzero $x\in M$ set $h(x)=|\tau(c)|^2 b_i$ if $x=c U^j u_i$ with $j\in\mathbb Z$ and $c\in K^\times$, and zero otherwise. Set $h(0)=0$. This is well-defined by (2) and invariant under $U$. Use the score
$$
                           f(x)=H(x)+h(x).
$$
Then $f(D_i x)=w_i|\tau(\ell_i x)|^2$. Equation (1) gives $f(x)-f(Ux)=2\sum_i f(D_i x)$, and the right side is quadratic. Thus the full pair preserves the sum of readings. Normalize on each list. For **either** test, nonuniqueness follows by [avoiding all rotations of the singular images](partial-fitting.md#finiteness-and-the-obstruction).

The series (1) is computed by solving $H-H\circ U=2\sum_i w_i|\ell_i|^2$ on this embedding, a nonsingular linear system. We explain finiteness of (2). In a common Jordan basis over a number field test projective equality of $U^k u_i$ and $u_l$. In each block the last nonzero coordinate must have the same index for both, with zero blocks matching. If any such index is at least two, the ratio of the preceding coordinate to this one changes by $k/\lambda$ in an upper Jordan block of eigenvalue $\lambda$. This gives at most one $k$ to check. Otherwise equality requires finitely many equations $(\lambda/\mu)^k=a$ between nonzero algebraic numbers by taking ratios against one reference coordinate. A non-torsion base bounds $k$ effectively by the absolute logarithmic height identity $h(a)=k h(\lambda/\mu)$. For torsion bases take residues modulo a common order, determined by finite degree bounds for roots of unity. If the solution set is infinite, the multiplier $|\tau(c)|$ tends to zero along it. In this case (2) is precisely $b_i=b_l=0$. Thus the remaining decision is linear feasibility over real algebraic numbers.

## Bounded ranks on a union of lines

Suppose a law exists and no finite place passes. Use [ranks](2026-12-26-ranks.md#the-certificate-and-the-representation) on all of $M$ by clearing denominators on each finite set. We claim there is a rank $\rho$ with these properties.

* For each $i$ there is a full lattice on $K u_i$ of rank at most $\rho$, and all its nonnegative pure translates have the same bound. Here a full lattice on the line has rank $[K:\mathbb Q]$ as an abelian group. The rank bound refers to the ordering of labels.
* On the labels of rank at most $\rho$ use the conserved reading $f$ equal to the weights at $\rho$ and zero below. There is a nonzero $v\in M$ with a full lattice on $K v$ of rank at most $\rho$ on which
  $$
                         g(y)=\sum_i f(D_i y)                        \tag{3}
  $$
  is a nonzero positive semidefinite quadratic form.

Here are the changes needed in [the proof with a full-rank letter](2026-12-26-noncentral-existence.md#a-lattice-allowing-a-long-inverse-at-the-end). Its lattice lemma uses only $d A\subset I$ and failure of all finite-place tests. Thus again for each $h$ we have a full lattice $L$ stable under $A$ and
$$
       \Gamma=U^{-b}L,\qquad \Gamma\subset U^{-b}I^h\Gamma,\qquad
                         b=O(1+h),
$$
with $L$ fixed. A fixed expression for $d$ by mixed words raised to the power $h$ gives words of length $O(h)$ with at least $h$ mixed steps whose images together span $M$. Choose $\dim_{\mathbb Q} M$ independent columns on a basis of $L$. Their entries are $\exp(O(h))$ in size. After applying $U^{-b}$ these columns give index at most $\exp(O(h+1))$ in $|\det_{\mathbb Q}U|^{-b}\Gamma$. Enlarge their list of words as in [the short sum argument](2026-12-26-noncentral-existence.md#short-sums-with-small-arguments) to obtain $O(h+1)$ words $P_s$ with
$$
                    \Gamma\subset \sum_s U^{-b}P_s\Gamma.
$$
For every $i$ include also a nonzero $D_i P_s$, available by spanning, so the selected image spaces include each $K u_i$.

Choose $h$ large. To supply the small real inverse in that argument use $U^{\pm N}P_s$ for **all** selected words. The sum map from the $P_s$ alone has a fixed real right inverse by spanning. Apply this inverse to $U^{-N}x_+$ and $U^N x_-$ for the expanding and contracting parts of $x$ and then choose $N\ge b$ large. This gives the small real preimages. Rounding in the kernel works unchanged and $O(h+1)$ slots fit in $2^h$ leaves.

The [two-halves induction](2026-12-26-noncentral-existence.md#how-to-control-a-backward-step-by-two-forward-experiments) now gives a greatest rank $\rho$ on the union of the groups $U^jP_s\Gamma$ for $j\ge-N$. Each nonzero group is a full lattice on a $K$-line. On each group (3) is quadratic by comparing a joint operation with separate splits. If it vanished on all these groups, the [tree argument](2026-12-26-noncentral-existence.md#a-nonzero-quadratic-reading-on-a-full-lattice) would force $f=0$ on them all. Indeed all inputs used to make $P_s x$ have zero $g$ along their pure descendants, so every mixed output on the first level has zero $f$. Then the whole tree has zero output weight, and the preceding negative translates have the same zero weight by the split equation. This contradicts attainment. Both properties follow.

## Average the scalar on all the lines at once

The individual readings $f(cu_i)$ need not be quadratic functions of $c$. We recover a common embedding and compatible weights by averaging, retaining the same scalar in all split equations.

For each $i$ choose an index $l$ and $k\ge0$ with $\ell_i U^k u_l\ne0$ by spanning. On a full lattice of $c\in K$ we have
$$
          0\le f(cu_i)\le g\left(\frac{c U^k u_l}{\ell_i U^k u_l}\right)
                       \le C\sum_\sigma|\sigma c|^2 .              \tag{4}
$$
Indeed the argument of $g$ lies in a group from (5) of the [preceding proof](2026-12-26-noncentral-existence.md#how-to-control-a-backward-step-by-two-forward-experiments) used above. The last bound is just continuity of the quadratic form extended over $\mathbb R$. Shrink the scalar lattice so that in addition each $cu_i$ lies in its selected group, and $cv$ lies in the group carrying the nonzero quadratic form from (3). Thus all of these estimates hold on one full lattice $J\subset K$. We can and do choose $v$ on the indicated line so that $Q(c)=g(cv)$ on $J$ is nonzero as a form.

On $K\otimes\mathbb R$ at least one diagonal block of $Q$ at an infinite place is nonzero by positivity. Fix an embedding $\tau$ there. We now take finite averages of
$$
                    \frac{f(tu_i)}{|\tau t|^2},\qquad t\in J\setminus\{0\}.
$$
We want the averaging measures asymptotically invariant under multiplication by any fixed $a\in K^\times$, and supported on elements with
$$
      \max_{\sigma\ne\tau,\bar\tau} |\sigma(t)|/|\tau(t)|\ \longrightarrow\ 0.
$$

Take the maximum over no other embeddings to be zero. Enumerate $K^\times$ as $a_1,a_2,\ldots$ and at stage $s$ take the law of $\prod_{j\le s} a_j^{m_j}$ with independent exponents uniform in $\{0,\ldots,s-1\}$. Its total variation change under multiplication by a fixed $a_j$ is at most $1/s$ once $s\ge j$. Multiply this whole law by one element of $K^\times$ chosen by archimedean approximation to make the displayed maximum at most $1/s$ on the finite support and its translates by the first $s$ elements. Finally multiply by a positive integer putting all of these scalars in $J$. Neither multiplication changes the invariance estimate.

By (4), pass to a subsequence so the averages have limits $w_i\ge0$. For any fixed $a\in K$ the averages of $f(ta u_i)/|\tau t|^2$ then tend to $|\tau a|^2 w_i$, by the same bound on the union of the two supports, including the zero case directly. At least one $w_i$ is positive. Indeed average
$$
        Q(t)=\sum_i f(t(\ell_i v)u_i)
$$
with this same denominator. On the left we obtain a strictly positive limit. At a real place only the chosen nonzero block remains in the limit. At a complex place the limit is half its real trace. To see this, the mean of $(\tau t)/\overline{\tau t}$ tends to zero by invariance under multiplication by one fixed element with nonreal image. This kills the two nonscalar terms in the quadratic expression on the unit circle. All other blocks cost $o(1)$ by the archimedean choice. This proves the positivity assertion.

## Returning to the same line

Split the label $tu_i$ through $k$ pure steps. Drop the final pure reading and average as above for this fixed $k$. This gives
$$
         w_i\ \ge\ 2\sum_{0\le j<k}\sum_l
                            w_l|\tau(\ell_l U^j u_i)|^2 .            \tag{5}
$$
Every $w_i$ is positive. Otherwise the span over $K$ of all $U^j u_i$ for indices of weight zero and $j\ge0$ would be invariant by (5), nonzero and annihilated by every $\ell_l$ of positive weight. This contradicts simplicity.

The entries $\tau(\ell_l U^j u_i)$ thus tend to zero as $j\to\infty$. The same holds with any fixed extra number of powers at either end. Apply the spanning assertions for rows and columns to conclude $\tau(U)^j\to0$. Hence (1) converges, and (5) gives $b_i\ge0$. If $U^k u_i=c u_l$, retain the final pure reading at step $k$ instead. The average gives equality in (5) with an extra term $|\tau(c)|^2 w_l$ on the right. The infinite series starting at $k$ is $|\tau(c)|^2 H(u_l)$. Subtraction proves (2) for every such contact. This proves necessity and the theorem. $\square$

For rational rank-one images and $K=\mathbb Q$ the archimedean test is impossible, since $U$ has nonzero integral determinant. Only the finite semigroup test remains in that case.

## A six-counter law missed by every conserved form

Take the real root $\alpha$ of $X^3-2X^2+X-1$, so $5/3<\alpha<2$. This cubic is irreducible by the rational root test and has a single real root, by its two negative critical values. Let $K=\mathbb Q(\alpha)$, $\Lambda=\mathbb Z[\alpha]^2$ and take a single mixed map
$$
           U=\operatorname{diag}(\alpha,\alpha^2),\qquad
           D=\alpha^m \begin{pmatrix}1&1\\1&1\end{pmatrix},
                          \qquad m\ge0.
$$
The complex embedding $\tau$ gives $z=\tau\alpha$ with $|z|^2=\beta=1/\alpha<3/5$. The two diagonal entries of $U$ generate $K$ with distinct minimal cubics, by their different expanding real roots. Polynomial evaluation therefore supplies both diagonal fields independently, and $D$ supplies the other matrix units. There is no finite place passing. The nonzero eigenvalue $2\alpha^m$ of $D$ is a unit away from two. Over two the eigenvalue $\alpha^{m+1}(1+\alpha)$ of $DU$ is a unit since $N(1+\alpha)=5$.

The image line $K(1,1)$ has no positive return. Thus with $w_1=1$ the exact remaining condition is
$$
  R_m=2\beta^m\left(\frac1{1-\beta}+\frac1{1-\beta^2}
                     +2\operatorname{Re}\frac1{1-\beta z}\right)\le1 .
$$
Indeed this sums $2\beta^m\sum_{j\ge0}|z^j+z^{2j}|^2$. The [exact checks](check_rank_one_lines.py) give $R_4>1>R_5$. Therefore **there is no law through $m=4$, and multiple laws from $m=5$ onwards**.

None of the positive cases has a conserved nonzero positive semidefinite form. On the real-place summand any such form vanishes since inverse powers of $U$ tend to zero there. Positivity then kills cross terms with that summand. Average the remaining form on $\mathbb C^2$ over common multiplication by a unit complex number. This commutes with all letters and gives a nonzero conserved Hermitian form if there was a nonzero form. On the image line its value at $(a,a)$ is $w|a|^2$. Telescoping to the first mixed step by strict decay of $\tau(U)^j$ would give $w=R_m w$, and $w=0$ forces the form zero by the same telescoping identity. This contradicts $R_m<1$.

In particular by the [mixed-path theorem](2026-12-26-external.md#the-part-of-the-law-forced-by-infinitely-many-mixed-outputs), on **every** nonzero list in every law here all paths except a countable set have total probability zero. The countable set consists of the paths making only finitely many mixed choices. This uses simplicity to ensure that any such starting list spans $M$ under the letters.
