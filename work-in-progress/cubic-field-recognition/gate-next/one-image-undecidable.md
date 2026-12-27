# Undecidability with one mixed image and one kernel

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [The parity lemma](odd-relations.md#an-undecidable-parity-of-products) · [Similarity convolution](shared-kernel.md#the-test-on-the-group-of-relative-maps) · [List balances](2026-12-26-ranks.md#the-certificate-and-the-representation) · [Exact checks](check_one_image_undecidable.py)

## One fixed lattice of possible mixed outputs

Use the same paired list gate and axioms as in [the sixteen-counter theorem](odd-relations.md#one-variable-matrix).

**Theorem.** Existence of a law on all lists is co-recursively-enumerable complete even under the following simultaneous restrictions.

* The labels lie in $\mathbb Z^{26}$. The return is one fixed hyperbolic lattice automorphism. The number of mixed matrices and all but one of these matrices are fixed.
* **Every mixed matrix has exactly the same kernel and exactly the same image on the integer lattice.** The common image has integer rank eight. Each mixed map restricts to an isomorphism of the rational span of the image.
* Over $K=\mathbb Q(\sqrt5)$ the unital rational algebra of the letters is $M_{13}(K)$. The common relative transformations are isometries at the contracting real place. No finite place passes, and the two infinite-place spectral radii are uniformly separated from one.
* The entire set of projective contacts on the mixed image consists of **five fixed points**. For each fixed gate they have free, pairwise disjoint orbits under the relative group.

The alternatives are zero laws and multiple laws. Thus even complete prior information on this contact geometry does not yield a general decision. The obstruction in this construction is whether a positive finite sum has an inverse in the $\ell^1$ convolution algebra of the relative group. The common image has dimension four over $K$ and codimension nine. The theorem does not assert undecidability for a common hyperplane image.

## A return with exactly five contacts

Let $K,\alpha,\sigma,\tau,\mathcal O$ be as in [the integral quaternion construction](odd-relations.md#integral-transformations-with-four-disjoint-orbits), so $\alpha=(3+\sqrt5)/2$ and $\tau\alpha=\alpha^{-1}$. Use
$$
   M=K[x]/\big(x^{13}-1-5(x+x^3+x^9)\big),\qquad
   \Lambda=\bigoplus_{k=0}^{12}\mathcal O x^k .
$$
Write $S$ for multiplication by $x$ and $U=\alpha^3 S$. Both $S$ and $S^{-1}$ are integral in the power basis. Each has squared Frobenius norm $88$. Hence $\|\tau U\|,\|(\sigma U)^{-1}\|\le\sqrt{88}\alpha^{-3}<1$ in the Euclidean operator norm. The return is a hyperbolic lattice automorphism.

Put
$$
   E=\{0,1,3,9\},\qquad W=\langle x^s:s\in E\rangle_K,\qquad
   E'=E\cup\{13\},\qquad L=x+x^3+x^9 .
$$

**Contact lemma.** For $k\ne0$ a nonzero vector $y\in W$ satisfies $U^k y\in W$ exactly when
$$
                 y\in K^\times x^s,\qquad k=r-s,\qquad
                        r,s\in E',\quad r\ne s.                   \tag{1}
$$

*Proof.* It suffices to test $S^k$ since the extra factor is scalar. The intersection dimensions over $\mathbb Q$ and $K$ are the same by base change. We compute ranks over $\mathbb Q_5$ using the power basis lattice. Bars below mean reduction modulo five, where $x^{13}=1$. To check $S^k y\in W$ we inspect the four columns $x^{k+s}$, $s\in E$, modulo the subspace $W$. We may change the source basis and divide columns by nonzero scalars before exhibiting independent reductions. In particular a full set of independent reductions proves injectivity.

The twelve nonzero ordered differences of $E$ are all distinct modulo thirteen. Thus if $k$ is nonzero modulo thirteen there is a unique representation
$$
                  k=i-j+13t,\qquad i,j\in E,\quad i\ne j,\quad t\in\mathbb Z .
$$
Three columns are already independent modulo five in the quotient. The remaining column is that from $x^j$. Its image is $x^i(1+5L)^t$. We use binomial series in the integral $5$-adic algebra, also for negative $t$.

If $i,j>0$, subtract $x^i$ and for $t\ne0$ divide the column by $5t$. Its reduction is $x^i L$. This is supported off $E\cup(i-j+E)$ modulo thirteen. Indeed a sum of two positive members of $E$ is never a member of $E$, as is immediate from the difference property with zero. We have full rank. At $t=0$ the source $x^j$ accounts for the one-dimensional kernel.

If $j=0$, use the source $1-5t L$ in place of $1$. Its image after subtracting $x^i$ has first surviving term
$$
                        -5^2 t(t+1)x^i L^2/2 .
$$
For $t\ne0,-1$ divide by the displayed scalar. The reduction $x^i L^2$ has some support outside $E\cup(i+E)$. The six unordered sums of two positive elements of $E$ are distinct modulo thirteen, with coefficients one or two, and are outside $E$. Their six translates by $i$ thus miss $i+E$ and cannot all lie in $E$. This again proves full rank. For $t=0,-1$ the indicated source is $1$ or $1+5L=x^{13}$, respectively, and maps exactly to $x^i$. For $i=0$ reverse time, which exchanges the two ends of each contact.

It remains to test $k=13t$ with $t\ne0$. On the three positive monomials $x^i$, subtract $x^i$ and divide by $5t$. Their reductions $x^i L$ are independent modulo $W$, since each has its own monomial $x^{2i}$. In place of $1$ take the source $1-5(t-1)L/2$. Modulo $W$ its image has first surviving term
$$
                       -5^3 t(t-1)(t+1)L^3/12 .
$$
For $t\ne1,-1$, division by the scalar gives reduction $L^3$. Its coefficient at $x^7$ is three modulo five from $1+3+3$, outside $E$ and the six pair sums. This gives full rank. At $t=1,-1$ the source is $1$ or $x^{13}$ and gives the unique contact line.

For clarity the divisions are uniform even when $t$ is arbitrarily close $5$-adically to an exceptional index. In $(1+z)^t(1-tz)$ the coefficient of $z^n$, $n\ge2$, is
$$
              -\frac{(n-1)(t+1)}{n}\binom t{n-1}.
$$
In $(1+z)^t(1-(t-1)z/2)$ for $n\ge3$ it is
$$
              -\frac{(n-2)(t+1)}{2n}\binom t{n-1}.
$$
They have the displayed factors in $t$ after clearing $n!$ and the unit two. The uncorrected expansion likewise has factor $t$ for $n\ge1$. After substituting $z=5L$ all higher terms vanish on reduction after the stated divisions, since $n-v_5(n!)>j$ for $n>j$ and $j=1,2,3$. This proves (1). $\square$

**Consequence.** If a nonnegative quadratic form $B$ at $\tau$ on $W$ has equal values at the two ends of every contact, then $B=0$. Indeed for $s\in E$ the positive time $13-s$ gives
$$
                \sqrt{B(x^s)}
                   =\alpha^{-3(13-s)}\sqrt{B(x^{13})}.
$$
The triangle inequality for the seminorm on $x^{13}=1+5(x+x^3+x^9)$ bounds $\sqrt{B(x^{13})}$ by at most $16\alpha^{-12}$ times itself. Thus it vanishes and so do all four basis values.

## Moving the five lines to free orbits

Use the [parity construction](odd-relations.md#an-undecidable-parity-of-products) for a fixed finitely presented group $G$ with recursively enumerable complete word problem. Adjoin two dummy generators with themselves as relators. This does not change $G$. The list of pairs from that construction, in $F\times F$, is
$$
             Z,\quad Z(a,a),\quad Z(r,1),\quad (v,1),
          \qquad Z=(z,z),\qquad v=[t,[s,w]],
$$
where $a$ runs over the presentation alphabet and $s,t$, $r$ over the relators, and $w$ is the input. Include also the inverses of **all except the last**. Call the resulting list $\mathcal T$, of fixed length $d$.

* If $w=1$ in $G$, there is a positive word of odd length in $\mathcal T$ equal to the identity. Indeed $(v,1)^{-1}$ is an even length word in the fixed generators and their inverses by the normal closure argument of the parity lemma.
* If $w\ne1$ in $G$, the subgroup generated by $\mathcal T$ has a sign character sending every member of the list to $-1$.

Act on the quaternion space $V$ by $y\mapsto p y q^{-1}$ as in [the free action](odd-relations.md#integral-transformations-with-four-disjoint-orbits). Its integral coordinate lattice $L_0=\mathcal O^4$ is preserved in both directions and its norm is positive definite at $\tau$. In addition to the four basis words $e_1=C_0,e_2=C_1,e_3=C_{-1},e_4=C_0 C_1$ use $e_5=C_1 C_0$. The five words are distinct nonempty words in the complementary free factor. The same normal form argument gives free and disjoint projective orbits for all five.

Write $e_5=\sum_{j=1}^4 b_j e_j$. All four coefficients are nonzero. In the notation $\delta=\alpha^2-1$, $u=\alpha^2+\delta$, put $\theta=(\delta u-\alpha^2)/(\alpha(1-u))$. Multiplication gives
$$
            (b_1,b_2,b_3,b_4)=(2\alpha-2u\theta,2\alpha+\theta,\theta,-1).
$$
At $\sigma$, $\theta<0$ and $2\alpha+\theta=(2\delta^2+4\delta+1)/(2\alpha\delta)>0$.

Choose the isomorphism $J:W\to V$ taking the ordered basis $1,x,x^3,x^9$ to
$$
          b_1 e_1,\qquad b_2 e_2/5,\qquad b_3 e_3/5,\qquad b_4 e_4/5.
$$
Then $J(x^{13})=e_5$. Transfer the action of $\mathcal T$ to $W$ via $J$, using the same symbol for the resulting indexed list of transformations $T$. They are isometries for $Q(y)=\tau N(Jy)$, where $N$ is the quaternion norm. All five projective contacts are separated exactly as claimed.

The $K$-algebra of the $T$ on $W$ is the full matrix algebra, already for the fixed letters. Indeed the two dummy symbols supply their diagonal pairs and their pairs with identity on the right. Hence they give left and right multiplication separately by two noncommuting quaternions. These two generate the quaternion algebra over $K$. For example the algebra is a division algebra since the norm is positive definite at $\tau$. A nonscalar element generates a quadratic subfield and an element not commuting with it lies outside that subfield, so the two elements generate a space of dimension at least four. Left and right multiplication by the whole quaternion algebra span its endomorphism algebra, as is also seen after scalar extension to a splitting field where they are left and right matrix units.

## One fixed integral output lattice

Let $\pi:M\to W$ be coordinate projection onto the powers indexed by $E$. In the chosen basis of $W$ put $L_W=\mathcal O^4$. The lattice $J^{-1}L_0$ is stable under every possible $T$ and its inverse. Rescale it by a fixed $K^\times$ scalar to an integral sublattice $L_1\subset L_W$ whose first Smith divisor is one. Indeed $\mathcal O$ is Euclidean for the absolute norm. In the basis $1,\alpha-1$ nearest-coordinate rounding leaves an error $a+b(\alpha-1)$ of absolute norm $|a^2+ab-b^2|\le3/4$. Clear denominators and divide by the gcd of the entries of the basis matrix. Thus for some $P\in\mathrm{GL}_4(\mathcal O)$ and nonzero $d_j\in\mathcal O$,
$$
       L_1=P\operatorname{diag}(1,d_2,d_3,d_4)L_W,\qquad
       B=P\operatorname{diag}(1,d_2,d_3,d_4)P^{-1}.
$$
This gives $BL_W=L_1$ with $B$ having eigenvalue one.

Use
$$
       D=\alpha^m B\pi,\qquad
       \mathcal P=(\underbrace{D,\ldots,D}_{d\text{ copies}},
                           \ (TD)_{T\in\mathcal T}).               \tag{2}
$$
The mixed maps all have kernel $\ker\pi$, take $\Lambda$ **onto** $L_1$ since $\alpha$ is a unit, and act invertibly on $W$ over $K$. Only one matrix varies. The eigenvalue $\alpha^m$ of $D$ precludes every finite place.

Choose $m$ fixed and sufficiently large that
$$
                   \|\tau U\|^2+2\sum_{A\in\mathcal P}
                                      \|\tau A\|^2<1               \tag{3}
$$
in the Euclidean operator norm. This is effective uniformly in the input since $\|T\|$ at $\tau$ is bounded by equivalence of the fixed $Q$ and Euclidean norms. It gives the strict upper bound for $\Phi$ at $\tau$. At $\sigma$ the pure term gives a strict lower bound greater than one using $\|(\sigma U)^{-1}\|<1$. As in [the spectral calculation](odd-relations.md#the-fixed-images-and-the-two-signs) there is no nonzero conserved positive semidefinite form.

The rational algebra contains $K$ as scalars. Indeed the minimal polynomial of $U$ over $K$ and its conjugate are coprime by the disjoint expanding and contracting spectra. Chinese remaindering with values $\alpha$ and $\tau\alpha$ gives a polynomial over $\mathbb Q$ taking $U$ to $\alpha I$, since the unique remainder modulo the product is fixed by conjugation. The algebra then contains $S$, and the splitting $W\oplus\ker\pi$ gives $\pi$ and the inverse of $D|_W$ extended by zero, both by polynomials in $D$ over $K$. Thus it contains each $T\pi$ and hence every endomorphism of $W$ extended by zero on $\ker\pi$. The $S^j W$ span $M$ since $1\in W$. The rows of $\pi S^j$ span its dual. Indeed the constant-coordinate row multiplied by $S$ gives the last-coordinate row, and successive multiplication gives all preceding rows up to multiples of the last. Multiplying the extended matrix units on both sides by powers of $S$ proves the full algebra assertion.

## The group average and the law

If $w\ne1$, write $\chi$ for the sign character. Use the surplus $a(0)=0$ on $W$ and
$$
        a(y)=Q(y)
         \begin{cases}
             1-\chi(g)&[y]=g[x^s]\ \text{for }s\in E',\\
             1&\text{on the other projective orbits}.
         \end{cases}
$$
The five free and disjoint orbits make this well defined. It vanishes at every contact and hence extends to a $U$-invariant function on $M$, zero outside the integer translates of $W$. Each $T\in\mathcal T$ gives $a(y)+a(Ty)=2Q(y)$. Therefore
$$
       R=2\sum_{A\in\mathcal P}a\circ A=4d\,Q\circ D,\qquad
       H=\sum_{n\ge0}\Phi^n(R)
$$
are quadratic at $\tau$, with the series converging by (3). The nonzero nonnegative $H$ is positive definite because its kernel is invariant under the full algebra. The reading $H+a$ has the split identity, with total mixed contribution quadratic. Its parallelogram identity supplies the joint balance, giving a law by normalization. There are multiple laws by the [singular-image argument](partial-fitting.md#finiteness-and-the-obstruction).

If $w=1$, the average
$$
                  (Pf)(y)=d^{-1}\sum_{T\in\mathcal T}f(Ty)
$$
has the following property. On the space of functions on $W\setminus\{0\}$ over $K$ with finite $\sup |f(y)|/Q(y)$, $I+P$ has a bounded inverse preserving the space of quadratic forms at $\tau$. Indeed an odd positive word of length $h$ gives
$$
                  P^h=\epsilon I+(1-\epsilon)P',
                     \qquad \epsilon=d^{-h}>0
$$
with $P'$ an average of isometries. Hence $I+P^h$ has an inverse by geometric series after division by $1+\epsilon$. Multiply by $I-P+P^2-\cdots+P^{h-1}$ to invert $I+P$. All these operations preserve the finite-dimensional closed subspace of quadratic forms. This calculation works in the $\ell^1$ group convolution algebra itself, since a probability average has norm one there. In the other case the sign character makes the group sum noninvertible.

## Why the inverse excludes every list law

We supply the rank and limit steps since $W$ is not a hyperplane. Suppose a law exists. Take [ranked weights](2026-12-26-ranks.md#the-certificate-and-the-representation) on $\Lambda$. The facts needed are a fixed rank $\rho$ and the conserved reading $f$ on the closed set $C$ of labels with rank at most $\rho$, equal to their positive weights at $\rho$ and zero below, such that $C$ contains a full lattice on $W$ and
$$
                         g(z)=\sum_{A\in\mathcal P} f(Az)
$$
is nonzero and quadratic there. Here is a direct proof.

Choose $0\ne e\in L_W$ with $Be=e$. The $\mathcal O$-span $\Lambda'$ of the forward word images of $e$, including $e$, is a full lattice in $M$ by the full algebra. It is invariant under all letters and $U$ acts bijectively since it has determinant of absolute value one on the underlying rational space. Choose finitely many words $Q_j$, including the empty word, whose $Q_j e$ generate $\Lambda'$ over $\mathcal O$. Choose $a\ge1$ with $2^a$ at least three times the number of words. For $P_j=Q_j D^a$ we have
$$
               \Lambda'=\sum_j P_j\Lambda'
$$
since $D^a e=\alpha^{ma}e$ and $\alpha$ is a unit.

As in [the two-halves argument](odd-relations.md#what-an-arbitrary-law-supplies-on-the-two-halves), each $v\in\Lambda'$ is a sum of $U^k P_j z_{kj}$, $k=-N,0,N$, with all $\|z_{kj}\|\le\|v\|/4+C_0$ for fixed $N,C_0$. Indeed the sum map of the $P_j$ has a fixed real right inverse. Apply it to $U^{-N}v_\sigma$ and $U^Nv_\tau$ on the two real summands, round to lattice inputs, and represent the bounded integral remainder at $k=0$. There are only finitely many remainder values.

The greatest rank $\rho$ on the union of $U^k P_j\Lambda'$, $k\ge-N$, is attained. To see this bound ranks first on a sufficiently large finite ball of arguments in $\Lambda'$ for $-N\le k\le0$, including a basis. Induct on the length of the argument. To bound $P_jv$, combine the shorter summands by the $a$ mixed additions $D$ in a depth-$a$ binary tree, padding zeros, then apply $Q_j$ singly. To bound $U^{-l}P_jv$ for $1\le l\le N$ successively, its pure successor was just bounded. Each mixed output has bounded rank by splitting $v$ into two shorter halves and using the joint step on their images under $U^{-l}P_j$. The split rank is the maximum of the output ranks, and forward pure steps cannot increase rank. This proves the assertion.

Comparing joint steps with separate splits gives the parallelogram identity for $g$ on each of the displayed groups. One such group is a full lattice on $W$ from the empty $Q_j$. If $g$ vanished there it would vanish on every group. Indeed after a sufficiently divisible scaling project onto that lattice by $\pi$, using $A\pi=A$ for all mixed letters and quadraticity on each group. Every input to the first level of a sum tree therefore has zero mixed total. Even if two inputs lie in different groups, their two pure outputs retain both input readings by the separate split identities. Joint conservation and nonnegativity give zero $f$ on **every** first-level mixed output. The higher levels and the subsequent single steps preserve zero by nonnegativity, so $f(P_jv)=0$ for every $j,v$. Telescoping the splits along the pure paths in the groups gives zero on the whole union, contrary to attainment. This proves the two required facts.

Extend $g$ on that lattice of $W$ to a nonzero nonnegative real quadratic form $g_W$ and put $q=g_W\circ\pi$ on the realification. For fixed $z\in M$ over $K$ and sufficiently divisible integers $n$ the total mixed reading at $nz$ is $n^2 q(z)$ since $\pi(nz)$ belongs to the chosen lattice. This statement uses only the mixed outputs, even if $nz\notin C$. On $y\in W$ we have
$$
                    f(ny)/n^2\le g_W((D|_W)^{-1}y)
$$
for sufficiently divisible $n$. Indeed the indicated lift times $n$ belongs to the same lattice, and one of its mixed outputs is $ny$.

Telescoping the split on $ny$ for any fixed number of steps now gives
$$
                      H=2\sum_{k\ge0}q\circ U^k
$$
finite on $W$, and hence on every $U^j W$ for $j\ge0$ by taking tails. These spaces span $M$. Bounds on a basis give convergence of the nonnegative series as a form. In particular $q\circ U^k\to0$, so $q$ annihilates the expanding summand and factors through $\tau$, as does $g_W=q|_W$. The lift bound is therefore at most a constant times $Q(y)$.

Take one common subsequence of $n=l!$ on which $f(ny)/n^2$ converges for every $y\in W$ over $K$, and call the limit $p(y)$. The lift bound gives $0\le p\le C_1 Q$. By (2) and the formula for the mixed total,
$$
                  d(I+P)p(y)=g_W((D|_W)^{-1}y).
$$
If $w=1$, the inverse just proved makes $p$ quadratic at $\tau$. Telescoping on the same multiples gives $p\ge H|_W$. At any contact $y,U^k y\in W$, $k>0$, retaining the last pure reading after $k$ steps gives
$$
                  (p-H)(y)=(p-H)(U^k y).
$$
The consequence of the contact lemma kills this nonnegative quadratic difference. Thus $q=\sum_{A\in\mathcal P}H\circ A$ by taking the limits of the mixed totals, and $H=\Phi(H)$, contradicting (3) since $q\ne0$.

This completes the reduction. The upper bound in the computability classification is again the [finite integer balance certificate](2026-12-26-ranks.md#the-certificate-and-the-representation). $\square$
