# Which symmetric pairs with difference outputs force Born?

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Earlier minimum-output paper](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex#L91-L123) · [Original list argument](../sections/onegate.tex#L61-L116)

## The criterion

Let $K$ have degree three, with real embedding $\sigma$ and nonreal embedding $\tau$, and let $\mathcal O$ be **any** order. Put $\nu(x)=|\tau x|^2$. Consider the single gate
$$
 R(x,y)=(ax+by,\ bx+ay,\ d_1(x-y),\ldots,d_l(x-y)),
 \qquad a+b=1,\qquad
 \nu(a-b)+2\sum_i\nu(d_i)=1.                       \tag{1}
$$
The coefficients are in $\mathcal O$, and $l\ge1$. Delete identically zero difference rows. We assume at least one difference row remains. If none remains, the square isometry is a signed permutation by the [square case](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex#L150-L158).

Use the list axioms of the [minimum-output paper](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex#L91-L123). Probabilities are normalized on nonzero lists. Permutation permutes them, zero padding preserves old entries, and applying (1) to any two entries preserves their combined probability and every outside probability. In the row experiment we start with the coordinate rows of $I_r$ and use precisely the reachable arrays.

**Theorem 1.** The following condition is necessary and sufficient for (1) to force the scalar Born rule on $\mathcal O$. It is also necessary and sufficient on $K$, and in the row experiment for each $r\ge1$.
$$
 \boxed{\quad
   (a,d_i)=\mathcal O\text{ for some }i,
   \qquad (b,d_j)=\mathcal O\text{ for some }j .
 \quad}                                                   \tag{2}
$$
The indices may differ. On scalars the rule is $P_h=\nu(x_h)/\sum_s\nu(x_s)$. On rows $x$ it is $\operatorname{tr}(\rho\,(\tau x)^*\tau x)$ for a unique positive semidefinite Hermitian $\rho$ of trace one. The theorem takes no continuity, global additive weight, auxiliary gate or field division on labels as input.

For one difference output (2) says exactly that **no prime reduces the gate to a subpermutation**. With several difference outputs, testing primes one at a time omits a possible joint obstruction. For a fixed side $s=a,b$, we need one difference coefficient avoiding all prime divisors of $s$.

**Corollary 2.** For every integer $A\ge1$, let $t$ satisfy
$$
 t^3-A t^2-2t-1=0.
$$
The gate $((1+t)x-ty,-tx+(1+t)y,t^2(x-y))$ forces Born in all three senses on $\mathbb Z[t]$ and every overorder. Thus the minimum is three on each of these orders. Indeed $t$ is a unit, and [Proposition 6.4](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex#L639-L657) gives the mixed signature and losslessness. The [universal floor](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex#L150-L158) gives sharpness. This settles the forcing question there for the entire family, including $A\ge2$.

## The joint obstruction

By (1), $\nu(a)+\nu(b)+\sum_i\nu(d_i)=1$, and the two columns are orthogonal. All displayed coefficients are nonzero with marked modulus strictly less than one. In particular $a,b$ cannot vanish since $a+b=1$.

Assume (2) fails for $s\in\{a,b\}$. For each $i$ choose a prime $\mathfrak p_i$ of the maximal order containing both $s$ and $d_i$, using lying over. Write $v_i$ for its additive valuation, with $v_i(0)=+\infty$. On a scalar list $L$ over $K$, put $m_i=\min_{x\in L}v_i(x)$ and
$$
 W_L(x)=\mathbf 1_{\{v_i(x)=m_i\text{ for every }i\}}.
$$
For rows take the minimum over coordinates to define $v_i(x)$. At every $i$ the first two outputs agree with the two inputs, in one common order, modulo terms of valuation at least $m_i+1$. All remaining outputs have valuation at least $m_i$, and difference output $i$ has valuation strictly greater than $m_i$ at its own prime. Hence all minima persist, the first two outputs carry the two indicators in the common order, and every difference output has indicator zero.

Normalize the sum of the usual squared marked norm and this indicator on each list. This law satisfies all the axioms, including on $K$, even when the minima are negative. A scalar pair $(1,n)$ with $n$ a positive rational integer divisible by all the residue characteristics distinguishes it from Born. On $I_r$ the coordinate probabilities are $1/r$. After splitting a coordinate row against zero, difference output $i$ has probability $\nu(d_i)/(2r)$, whereas any density matrix matching the root gives $\nu(d_i)/r$.

### An example where every single prime passes

In $\mathbb Z[\theta]$, $\theta^3=2$, give coordinates on $1,\theta,\theta^2$. Take
$$
 u=(2846,2259,1793),\quad d_1=(6659,5285,4195),\quad
 d_2=(10399,8254,6551),\quad a=1+u,\quad b=-u.
$$
The formula $\widetilde{(x,y,z)}=(x^2-2yz,2z^2-xy,y^2-xz)$ for the adjugate gives
$\widetilde{1+2u}+2\widetilde{d_1}+2\widetilde{d_2}=1$. The two difference coefficients have coprime norms $3379$ and $4055$, so at least one difference row survives at each prime. Nevertheless $b,d_1$ both vanish under $\theta\mapsto 7$ in $\mathbb F_{31}$ and $b,d_2$ both vanish under $\theta\mapsto3$ in $\mathbb F_5$. The joint law just constructed rules out forcing. The [exact checks](check_difference_gates.py) also cover Corollary 2 and the tree below.

## Small elements as short sums of products

We now assume (2). Work in $B=\mathbb Z[a,b,d_1,\ldots,d_l]$. Each ideal equality in (2) also holds in $B$ by lying over, since $\mathcal O$ is integral over $B$. Write the indexed scalar column obtained from $R(x,0)$ as
$$
 D=(a,b,d_1,\ldots,d_l).
$$
A word is a product of letters of $D$, allowing the empty product. A single occurrence of $x$ can always supply a specified word times $x$ by scalar splitting, keeping every unused output. For every letter $s$, integrality gives $|\sigma s|\nu(s)=|N(s)|\ge1$, so $|\sigma s|>1$. Such a letter is nonrational and $B$ is an order.

**Lemma 3.** Every $z\in B$ with $|\tau z|\le1$ is a sum of at most
$C(1+\log(1+|\sigma z|))$ words, with $C$ depending only on $D$. All signs in the sum are positive.

*Proof.* One of $a,b$ has negative real embedding, since they sum to one and both have real modulus greater than one. Call this letter $v$. For some positive odd $h$, $\Re((\tau v)^h)\le0$. Indeed take the smallest odd $h$ with $h|\arg(\tau v)|\ge\pi/2$. If $h>1$ the angle so obtained is less than $3\pi/2$. Thus
$$
 (X-\sigma(v^h))(X^2-2\Re(\tau(v^h))X+\nu(v^h))
$$
has nonnegative integral coefficients and positive constant term $c$. Evaluation at $v^h$ makes $-c$ a sum of words. Add $c-1$ empty words to obtain $-1$. Every fixed element of $B$ is consequently a sum of words.

Fix one letter $s$. The image $\tau B$ is dense in $\mathbb C$ because it contains the lattices $(\tau s)^j(\mathbb Z+(\tau s)\mathbb Z)$ whose mesh tends to zero. Each of the finitely many cosets of $sB$ is dense in this embedding as well. In each coset choose finitely many digits whose open disks of radius $|\tau s|$ cover the closed unit disk. For $z$ in the strip choose such a digit $u$ in its coset with $|\tau(z-u)|<|\tau s|$. Then $z'=(z-u)/s$ belongs to the strip and
$$
 |\sigma z'|\le |\sigma s|^{-1}|\sigma z|+C_0 .
$$
After $O(1+\log(1+|\sigma z|))$ divisions the real coordinate is bounded by a fixed constant. The possible final remainders are finite by discreteness in the full Minkowski embedding. Expand the digits and these remainders as fixed sums of words and undo the divisions by multiplying by powers of $s$. This proves the estimate. $\square$

## Making the same label in different circuits

An array is a finite list of scalars or rows. A copy of $hA$ means a disjoint set of labels obtained by multiplying every entry of the array $A$ by $h$. All the circuits below keep the other outputs. The proof uses equality of actual labels and their multiplicities.

Choose $d$ coprime to $b$ and $e$ coprime to $a$ among the difference coefficients, allowing equality. The triples
$$
 (h_1,h_2,h_3)=(ab,ad,be),
 \qquad
 (p_1,p_2,p_3)=(ab,a^2d,b^2e)
$$
each generate the unit ideal of $B$. A prime containing $ab$ would contain exactly one of $a,b$, in which case one of the remaining entries survives.

For every $m\ge1$ there are $u_{j,m}\in B$ with
$$
  1=\sum_j h_j^m u_{j,m},
  \qquad \max_{\iota=\sigma,\tau}|\iota u_{j,m}|\le C_1^m.     \tag{3}
$$
Take a fixed Bézout identity for $(h_j)$ to power $3m$ and assign each term to one index appearing at least $m$ times. Removing the corresponding $h_j^m$ leaves the displayed exponential bound by the multinomial theorem. The same assertion gives $1=\sum_j p_j^k v_{j,k}$ for every $k\ge1$.

One selected output can have the six inputs
$$
 T(u_1,u_2,v_1,v_2,w_1,w_2)
   =a^2d(u_1-u_2)+ab(v_1+v_2)+b^2e(w_1-w_2).        \tag{4}
$$
To form it use the two indicated difference outputs, then apply $L(x,y)=ax+by$ as $L(L(d(u_1-u_2),v_1),L(v_2,e(w_1-w_2)))$. Each $L$ is the first output of the given gate. Composing this construction on a full tree of depth $k$ gives, for each $j$, at least $2^{k-1}$ disjoint input positions of coefficient $+p_j^k$. Follow at every level the two positions for that index and take the positive products. These three sets of positions are disjoint.

**Lemma 4.** Fix a nonzero root $A$. Let $M$ be the additive group generated by individual values reachable from $A$. If $z\in M$ and $t\in B$ obeys
$$
   |\tau t|\le \eta^n,\qquad |\sigma t|\le C_2^n,
   \qquad 0<\eta<1,\quad C_2>1,                         \tag{5}
$$
then $tz$ is reachable for all sufficiently large $n$, uniformly over $t$. Any fixed finite number of such requests can be met together. There is also a scalar column $D'$ reachable from $(1)$ in which every nonzero entry occurs at least twice.

*Proof.* Put $m=\lceil\sqrt n\rceil$, $k=1+\lceil 2\log_2 n\rceil$. Apply the scalar column $D$ through $2m$ full levels to $A$. For each $j$ this gives at least $\binom{2m}m$ copies of $h_j^m A$ indexed by words with $m$ of each of the two specified positions. These three sets of words are disjoint.

Write $z$ as a fixed finite signed sum of reachable $x$. For each summand with sign $\epsilon$ expand
$$
 \epsilon t x=\sum_{i,j}p_i^k h_j^m
                 \big(\epsilon t v_{i,k}u_{j,m}\big)x.
$$
The elements in parentheses have marked modulus at most one for all large $n$, by (3), (5) and $m+k=o(n)$. Their real moduli are at most exponential in $n$. Lemma 3 expresses each as $O(n)$ words, uniformly. For a word $W$ from the $i,j$ term, run the circuit for $x$ on one fresh $h_j^m A$, then scalar split the specified occurrence to supply $W h_j^m x$. Feed this to one positive $p_i^k$ position of (4) iterated $k$ times. Fill all remaining inputs by zeros. There are enough positions since $2^{k-1}\ge n^2$. The total number of copies consumed for any fixed number of requests is $O(n)$, less than $\binom{2m}m-2$ for large $n$. The selected outputs give all the requests.

For the duplicate column start at $(1)$ and use the same $2m$ levels. Reserve the copies needed to make **twice**, by identical disjoint circuits, one occurrence of $s^n$ for each indexed letter $s$ of $D$. These requests meet (5), as $D$ is fixed and every letter contracts at $\tau$. Every extra output of a reserved circuit has its twin in the other circuit. On all unreserved words complete the scalar splitting to depth $n$. For each mixed prefix of length $2m$, at least two permutations of its multiset remain, giving equal outputs with the same suffix. A word whose prefix is pure but whose suffix contains a different letter also has a twin. Exchange a prefix letter with this different one. The resulting prefix has counts $2m-1,1$, so it was never reserved when $m\ge2$. Finally pure words have the reserved copies of $s^n$. Remove final zeros. This is the asserted $D'$. $\square$

## From a list law to one functional equation

Fix the root $A$ and a valid law. As in the [one-gate argument](../sections/onegate.tex#L61-L116), every reachable occurrence of $x$ has the same probability $w(x)$ within this experiment. Here are the details needed for a general column. First split $A$ by $D'$ to get separate copies $cA$ indexed by the positions of $D'$. For two circuits $C,C'$ producing $x$, run $C$ on one such copy and $C'$ on its twin. The two $cx$ labels have equal probability by permutation equivariance. Changing any other copy's circuit leaves an observed label's probability unchanged, by preservation outside the operated block. Swapping identical copies shows that the two choices of circuit give equal probabilities on the same copy. Summing over copies proves the assertion, since running $C$ on all copies gives the same list as first running $C$ and then splitting every output by $D'$. In the latter order the daughters of the specified $x$ have its original total probability, accounting for every multiplicity. The same holds for $C'$. Zeros have probability zero by normalization, padding and symmetry.

The group $M$ is a $B$-module because every letter is available by scalar splitting. By Lemma 4, for each $z\in M$ define
$$
 F(z)=\sum_{t\in D^n} w(tz)
$$
for sufficiently large $n$, summing over indexed words. Indeed all such words meet (5) with fixed constants. Increasing $n$ leaves the sum unchanged by scalar splitting, and $F=w$ on reachable values. For each $x,y$ in $M$ and each sufficiently long word $t$, Lemma 4 makes $tx,ty$ available together. Apply the gate, then sum the resulting identities. We have $F\ge0$, $F(0)=0$ and
$$
 F(x)+F(y)=F(ax+by)+F(bx+ay)+\sum_i F(d_i(x-y)).        \tag{6}
$$
There is no bound of one imposed on the extension $F$.

## The quadratic part

Let $E(x)=(F(x)+F(-x))/2$, and $v=a-b$. The even function $E$ satisfies (6). Substitute $(x,y)=(w+z,w-z)$ and subtract the instance $w=0$. The defect
$$
 G(z,w)=E(z+w)+E(z-w)-2E(z)-2E(w)
$$
satisfies $G(z,w)=G(vz,w)$, hence also $G(z,w)=G(vz,vw)$ by symmetry. Therefore
$$
 Q(z)=E(z)-E(vz)=\tfrac12\sum_i E(2d_i z)\ge0           \tag{7}
$$
satisfies the parallelogram identity. This step uses the [defect comparison](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex#L437-L463) without a recurrence on units.

For clarity, $Q$ satisfies (6) by commutation with $v$. Polarization gives a positive semidefinite quadratic form on the rational span of $M$ by the usual additive polarization identity. This span is $K$ for scalar lists and $K^r$ for coordinate roots, since it contains the root entries and is stable under the order $B$. Extend the form by its finite matrix in real Minkowski coordinates. It stays positive semidefinite by density. The equation $Q(x)=\sum_{s\in D}Q(sx)$ kills the restriction to the real part since $\sum_s(\sigma s)^2>1$. Positivity kills its cross terms. On the complex part only a Hermitian form survives, since the complex symmetric square is multiplied by $\sum_s(\tau s)^2\ne1$. Equality to one would require all $\tau s$ real by $\sum_s|\tau s|^2=1$, impossible for a nonrational cubic letter. This is the [stationary form argument](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex#L349-L355). In particular $Q(cz)=\nu(c)Q(z)$ for $c\in B$.

By (1), $\nu(v)<1$. The even function
$$
 H(z)=E(z)-Q(z)/(1-\nu(v))
$$
satisfies (6), $H(vz)=H(z)$ and $H\ge0$. For the last claim evaluate at $v^n z$ and let $n$ tend to infinity, using $E\ge0$. The equality at $w=0$ from (7) applied to $H$ shows
$$
                         H(2d_i M)=0\quad\text{for all }i.    \tag{8}
$$

## Eliminating the residual law

**Lemma 5.** The function $H$ factors through $M/NM$ for some positive rational integer $N$.

*Proof.* Write the output rows as $\alpha_jx+\beta_jy$, $1\le j\le q=l+2$. Both coefficients of each row are nonzero. The group $M$ is a finitely generated free abelian group, being a subgroup of the span of the root entries over the order $B$. Each nonzero coefficient multiplies $M$ into a subgroup of finite index. By (8) let $L=2d_1 M$. For fixed $x$ and all $y\in L$,
$$
                  H(\alpha_jx+\beta_jy)\le H(x).
$$
It follows that $H$ is bounded on $\alpha_j M$. Indeed take finitely many representatives of its images modulo $\beta_j L$, each represented by some $\alpha_j x$. Equation (6) with $y=0$ now bounds $H$ on all of $M$.

Choose $N$ with $NM\subseteq\bigcap_j\beta_j M$. For $u\in NM$, take $w_j\in M$ with $\beta_j w_j=u$. Apply to (6) the commuting finite differences in the directions $(u,-\alpha_j w_j)$ for all $j$, then one more difference in direction $(u,0)$. Each output term is killed by its own difference, and the last kills $H(y)$. Thus $\Delta_u^{q+1}H(x)=0$. On every line $x+\mathbb Z u$ the function is a bounded polynomial sequence and hence constant. $\square$

Write $G_0=M/NM$ temporarily for the finite module, with $H$ viewed on it. Average (6) over independent uniform $x,y\in G_0$. Both first outputs are uniform, by $a+b=1$. All other terms are nonnegative, so
$$
 H(d_iG_0)=0\quad\text{for every }i,\qquad
 H(x)=H(ax)+H(bx).                                      \tag{9}
$$
Use the finite module decomposition
$$
 G_0=U_a\oplus U_b\oplus V,
$$
where $a$ is nilpotent on $U_a$, $b$ is nilpotent on $U_b$, and both are invertible on $V$. To obtain it, split off the stable kernel of $a^n$ from the stable image, then split the latter by $b$ in the same way. These splittings commute with the $B$ action. On $U_a$, $b=1-a$ is invertible, as is $e$ since $(a,e)=B$. Similarly $a,d$ are invertible on $U_b$. Thus (9) gives $H(U_a)=H(U_b)=0$. Summing the second identity of (9) over $V$ gives $H(V)=0$.

If $u\in U_a$ and $w\in V$, take zero-weight inputs $b^{-1}u$ in $U_a$ and $a^{-1}w$ in $V$. Their second output gives $H(u+w)=0$. Likewise $H(U_b+V)=0$. Choose $n$ killing $U_a$ by $a^n$ and $U_b$ by $b^n$. Iterating (9) through $2n$ levels leaves only terms with one of these two powers as a factor, all of weight zero. Therefore $H=0$.

Finally $O=F-E$ is odd and $|O|\le E$. Averaging its instances of (6) at $(x,0)$ and $(0,x)$ gives $O(x)=O(ax)+O(bx)$. Iteration bounds $|O(x)|$ by $(\nu(a)+\nu(b))^n E(x)$ since $E=Q/(1-\nu(v))$ is Hermitian on the marked part. This tends to zero. Hence $F=E$.

For a scalar root normalization now gives exactly Born. For a coordinate root the Hermitian form is the stated trace formula with trace fixed to one at $I_r$. It is unique because the reachable probabilities determine $F$ on $M$, hence its polarized form on the rational span and its extension. Conversely every such form gives a valid rule since the gate is a marked isometry. This proves Theorem 1. $\square$
