# Existence of a list law is undecidable on sixteen counters

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [List axioms](2026-12-26-all-paired.md#the-gate-and-the-criterion) · [Ranks from balances](2026-12-26-ranks.md#the-certificate-and-the-representation) · [Quadratic sums with nonquadratic terms](nonquadratic-images.md#an-exact-criterion-with-one-nonperiodic-hyperplane) · [Exact checks](check_odd_relations.py)

## One variable matrix

Consider a [single integer gate with an external pure return](2026-12-26-external.md#the-part-of-the-law-forced-by-infinitely-many-mixed-outputs) on lists. The return $U$ is separate from the finite indexed family $\mathcal P$ of mixed maps and in our construction is never one of them. Its action on any two positions is
$$
          (x,y)\longmapsto
        \big((D(x+y),D(x-y))_{D\in\mathcal P}, Ux,Uy\big).
$$
Probabilities on nonzero lists are normalized and permutation equivariant, zeros are null, padding preserves old probabilities, and a step preserves all spectator probabilities and the operated total.

**Theorem.** Existence of such a law on all lists is co-recursively-enumerable complete under computable many-one reductions. This holds on $\mathbb Z^{16}$ with a fixed number of mixed maps, a fixed hyperbolic lattice automorphism $U$ and **only one mixed matrix varying**. All images and all kernels over the rationals stay fixed. Every mixed map has rank at most eight over $\mathbb Q$.

The gates have the full rational algebra $M_8(\mathbb Q(\sqrt5))$. No finite place passes the [nilpotence test](hyperplane-spectrum.md#the-spectral-test). At the two infinite places the spectral radii of
$$
                  \Phi(H)=H\circ U+2\sum_D H\circ D
$$
on symmetric forms are bounded strictly above and strictly below one, respectively, with uniform gaps. No gate in the construction admits a nonzero conserved positive semidefinite form. The alternatives are **no law and multiple laws**. Even the one varying matrix has a fixed image on the integer lattice.

The proof uses the same moving mixed image several times. On it each pair of mixed maps requires two readings to sum to a quadratic form. Following the equations around an odd relation recovers an individual quadratic reading. When there is no odd relation, signs on four projective orbits give a law. All of this takes place on vectors over a number field. No continuity or measurability of a law is assumed.

## An undecidable parity of products

Fix a finite presentation $G=\langle X\mid R\rangle$ with recursively enumerable complete word problem. Here is a way to obtain the exact degree of undecidability used below. For a recursively enumerable complete set $E\subset\mathbb N$, take the recursively presented group
$$
       \langle a,b,t\mid [t,a^n b a^{-n}]=1\ (n\in E)\rangle ,
       \qquad [u,v]=uvu^{-1}v^{-1}.
$$
In the free group $F(a,b)$ the elements $c_n=a^n b a^{-n}$ freely generate their subgroup, by expanding a reduced product after collecting powers of each successive $c_n$. Write $L=\langle c_n:n\in E\rangle$. On $F(a,b)\times\mathbb Z/2$, let $a,b$ act by left translation and let $t$ add $1_L$ of the first coordinate to the second. Then $t$ commutes with translation by $c_n$ exactly for $n\in E$, as seen by testing the identity for the reverse implication. Thus the indicated commutator is trivial in the presentation exactly for those $n$. By Higman's embedding theorem for finitely generated recursively presented groups (G. Higman, *Subgroups of finitely presented groups*, 1961), embed this group into a fixed finitely presented $G$. The three images are fixed finite words. Substitution gives the reduction, and equality to the identity is recursively enumerable by listing products of conjugates of relators and their inverses.

Let $F$ be free on $X$ and three additional symbols $s,t,z$. For an input word $w$ on $X$, set
$$
            u=[s,w],\qquad v=[t,u],\qquad Z=(z,z).
$$
In $F\times F$ use the following list of generators, of fixed length $d$:
$$
        Z,\qquad Z(x,x)\ (x\in X\cup\{s,t\}),\qquad
        Z(r,1)\ (r\in R),\qquad (v,1).                          \tag{1}
$$
In a word of these generators count both a generator and its inverse as length one.

**Parity lemma.** The identity admits an odd length word in (1) if and only if $w=1$ in $G$.

Indeed the diagonal pairs on $X,s,t$ and the relator pairs all have even length expressions. Conjugating the latter by the former gives even length expressions for $(h,1)$ throughout the normal closure of $R$ in the free group on $X,s,t$. If $w=1$, then $v$ belongs to that closure. Comparing with the last generator gives an odd relation.

If $w\ne1$, let $B=G*\langle s\rangle$. In $B$ the element $u=sws^{-1}w^{-1}$ has infinite order by free product normal form. Let $X,s$ act on $B\times\mathbb Z/2$ by left translation in the first coordinate. Choose $\eta:B\to\mathbb Z/2$ satisfying $\eta(ub)=\eta(b)+1$ by alternating along each infinite orbit. Let $t$ add $\eta(b)$ to the second coordinate and let $z$ act trivially. This defines a representation $\rho$ of $F$. The relators act trivially and $\rho(v)$ is the flip $J$ of the second coordinate. It is a central involution in the image.

On the subgroup generated by (1) every $(p,q)$ satisfies
$$
                     \rho(p)=J^{e(p,q)}\rho(q).
$$
The exponent is uniquely defined modulo two and additive by centrality, as is seen first on the generators and then on products. Adding the exponent sum of $z$ in $p$ modulo two gives a character sending **every** generator in (1) to $1\in\mathbb Z/2$. This excludes odd relations and proves the lemma.

## Integral transformations with four disjoint orbits

Put
$$
     K=\mathbb Q(\sqrt5),\qquad \alpha=(3+\sqrt5)/2,\qquad
     \mathcal O=\mathbb Z[\alpha],\qquad \delta=\alpha^2-1 .
$$
Write $\sigma$ for the displayed embedding and $\tau$ for the other, with $\tau\alpha=\alpha^{-1}$. Use the quaternion algebra $V$ on $1,i,j,ij$ with
$$
    i^2=j^2=\delta,\qquad ij=-ji.
$$
Its coordinate lattice $L=\mathcal O^4$ is a ring, and the multiplicative norm is
$$
                  N(a+bi+cj+eij)=a^2-\delta(b^2+c^2)+\delta^2e^2 .
$$
At $\tau$ this is positive definite. Use $Q(y)=\tau N(y)$ on $V$, also denoting its real extension at $\tau$ by $Q$.

The two norm-one units $A=\alpha+i,\ B=\alpha+j$ generate a free group even modulo scalar elements. To see this at $\sigma$, put $i=\sqrt\delta\,\operatorname{diag}(1,-1)$ and $j=\sqrt\delta\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$. Then $A$ is diagonal with entries $h,h^{-1}$ for $h=\alpha+\sqrt\delta>3$, and $B$ has the same eigenvalues with axes rotated through $\pi/4$. On the real projective line the four open angular neighborhoods of their eigenlines of half-width $\arctan(1/3)<\pi/8$ are disjoint. Each of $A,B,A^{-1},B^{-1}$ sends the complement of its repelling neighborhood inside its attracting one, since $3h^{-2}<1/3$. Apply any nonempty reduced word to a point outside the four neighborhoods. This proves the claim.

The elements $C_n=A^n B A^{-n}$, $n\in\mathbb Z$, are free generators of their subgroup by the same normal form argument as for $c_n$. Embed $F$ as the subgroup generated by distinct $C_n$ for $n\ge2$, one per free symbol. Let $F\times F$ act by
$$
                         y\longmapsto p y q^{-1}.                 \tag{2}
$$
These are $K$-linear maps preserving $Q$ and $L$ in both directions. In the complementary free factor generated by $C_0,C_1,C_{-1}$ choose
$$
               e_1=C_0,\qquad e_2=C_1,\qquad
               e_3=C_{-1},\qquad e_4=C_0 C_1 .
$$
They are a $K$-basis of $V$. Indeed $C_{\pm1}=\alpha+(\alpha^2+\delta)j\pm2\alpha ij$, so the first three span $1,j,ij$ and the last has $i$-coefficient $-2\alpha\delta$.

The four projective points $[e_j]$ have **free and disjoint** orbits under (2). An equality $p e_j q^{-1}=c e_k$ with $c\in K^\times$ becomes an equality of free words after passage modulo scalars. Since $e_j,e_k$ are distinct words for distinct indices, free product normal form forces $j=k$ and $p=q=1$. In particular the representation is faithful even projectively.

Write $T_1,\ldots,T_d$ for the transformations (2) from (1), with only $T_d$ depending on $w$. They have an odd product equal to the identity, using inverses as necessary, exactly for $w=1$ in $G$.

## The fixed images and the two signs

Use $M=V\oplus V$, lattice $\Lambda=L\oplus L$ and
$$
         U(x,y)=(\alpha x,\alpha^2 y),\qquad
         X=V\oplus0,\quad Y=0\oplus V,\quad W=\{(v,v):v\in V\}.
$$
Here and below $X$ denotes the first summand, the presentation alphabet being no longer needed. The return is a lattice automorphism since $\alpha^{-1}=3-\alpha$. Its eigenvalues are all strictly expanding at $\sigma$ and strictly contracting at $\tau$.

Let $\ell_j$ be the dual basis to $e_j$ on $V$, $P_j=e_j\ell_j$, $R=(\sum e_j)(\sum\ell_j)$. Fix a positive integer $b$ clearing denominators of all $P_j,R$ in the lattice coordinates. Fix distinct positive integers $t_1,\ldots,t_d$, say $t_i=i$. For a positive integer $m$ use the following mixed letters, **all multiplied by** $\lambda=\alpha^m$:
$$
\begin{array}{lll}
      (x,0),\quad (0,y),\quad (bRx,0),\\[1mm]
      (bP_j x,bP_j y) &&(1\le j\le4),\\[1mm]
      (v_i,v_i),\quad (T_i v_i,T_i v_i),\qquad v_i=x+t_i y
                     &&(1\le i\le d).
\end{array}                                                        \tag{3}
$$
They act on $(x,y)$. Call the first two scaled letters $D_X,D_Y$ and write $Z_j=Ke_j\oplus Ke_j$ for the plane images in the second row. The third row has common image $W$, with common kernel within each pair. Every letter preserves the lattice. Both outputs of each pair of maps have image the entire diagonal lattice on $\Lambda$, since $T_i$ and $\lambda$ are lattice automorphisms on $L$.

The unital rational algebra is $\operatorname{End}_K(M)$. Indeed the two distinct irreducible minimal polynomials of $\alpha,\alpha^2$ supply both independent scalar fields on $X,Y$ by polynomials in $U$. The $P_j$ then give the individual coordinate projectors in this basis on each half. Sandwiching $R$ yields all matrix units on $X$. The first map of any pair in the third row links corresponding coordinates in both directions since $t_i\ne0$. The first mixed letter has eigenvalue $\lambda$, a unit at every finite place.

On $M_\tau$ use the norm with square $Q(x)+Q(y)$. Choose $m$ once so that
$$
              \alpha^{-2}+2\sum_{D\in\mathcal P}
                              \|\tau D\|_{\rm op}^2<1.             \tag{4}
$$
Before multiplication by $\lambda$ each third-row letter has squared norm $2(1+t_i^2)$ independently of the word, since $T_i$ is an isometry. Thus this choice is effective and uniform. In the norm on forms from the unit sphere, (4) bounds $\|\Phi\|$ strictly below one at $\tau$. At $\sigma$, $\Phi^k$ applied to the Euclidean norm squared dominates its pullback by $U^k$, giving spectral radius at least $\alpha^4$. A conserved nonnegative form on the realification would vanish on the expanding block by applying $H\ge H\circ U$ to inverse iterates, hence have no cross terms by positivity. On the other block (4) makes it zero.

## No odd relation gives a law

If there is no odd relation, length modulo two gives a sign character $\chi$ on the group $\Gamma$ generated by the $T_i$, sending every $T_i$ to $-1$. On $W$ identified with $V$ put $a(0)=0$ and
$$
       a(v)=Q(v)
       \begin{cases}
          1-\chi(g)&[v]=g[e_j]\text{ for some }g\in\Gamma,\ j,\\
          1&\text{on all other projective orbits}.
       \end{cases}
$$
The orbit calculation gives well-defined nonnegative values. They vanish on the four basis lines, scale by $|\tau c|^2$ under multiplication by $c\in K$, and satisfy
$$
                      a(v)+a(T_i v)=2Q(v).
$$
Extend to a $U$-invariant function $a$ on $M$ by assigning the indicated values along all integer translates of $W$, and zero elsewhere. Distinct such translates meet only at zero. They miss $X,Y$ away from zero. All intersections with the planes $Z_j$ come from the four basis lines, so $a$ vanishes on every image in the first two rows of (3).

Consequently $S=2\sum_D a\circ D$ is a positive definite form at $\tau$, namely $4|\tau\lambda|^2\sum_i Q(x+t_i y)$, as there are at least two distinct slopes. By (4) the series $H=\sum_{k\ge0}\Phi^k(S)$ converges to a positive definite form. The reading $f=H+a$ obeys
$$
                         f-f\circ U=2\sum_D f\circ D .
$$
The right side is quadratic, so its parallelogram identity gives the full joint balance. Normalize $f$ on each list. There is a second law, for example by increasing $a$ by one on the pure orbit of a lattice point outside all pure translates of all mixed images. Take $(e_1,e_2)$, whose coordinates are nonzero and independent. This preserves all the balances and changes its probability against any nonzero label on $X$.

## What an arbitrary law supplies on the two halves

For the converse use [the rank representation](2026-12-26-ranks.md#the-certificate-and-the-representation) on the integer lattice. Write $r(x)$ for the rank of a nonzero label, putting $r(0)$ below all such ranks. Then
$$
    r(x)=\max\big(r(Ux),\max_D r(Dx)\big),\qquad
    r(D(x+y))\le\max(r(x),r(y)).
$$
We first show that the ranks on $\Lambda\cap(X\cup Y)$ have a greatest value $\rho$. Here is the [two-halves argument](2026-12-26-noncentral-existence.md#how-to-control-a-backward-step-by-two-forward-experiments) in this setting.

On either summand take its lattice $L_0$ and write $P$ for the restriction of its mixed projection $D_X$ or $D_Y$. It is multiplication by the unit $\lambda$. For fixed sufficiently large $N$ every $v\in L_0$ has an expression
$$
            v=\sum_{k=-N,0,N} U^k P^2 z_k,\qquad z_k\in L_0,\qquad
                   \|z_k\|\le\|v\|/4+C.                          \tag{5}
$$
Indeed the real preimages of the expanding component under $U^N P^2$ and of the contracting component under $U^{-N}P^2$ have norm at most $\|v\|/4$ for large $N$. Round to the lattice. The remaining error is bounded independently of $v$ and belongs to $L_0$. Use $P^{-2}$ on it to give $z_0$.

On both summands take the maximum rank of $U^kP^2 v$ for $-N\le k\le0$ and $v$ in a sufficiently large fixed lattice ball containing a basis. Induct on $\|v\|$. To bound $r(P^2v)$ use (5) with shorter arguments and a zero fourth summand. At each level of the two-level binary tree use the sum output of the appropriate mixed projection. Positive pure powers cannot increase rank. Then bound $r(U^{-j}P^2 v)$ for $1\le j\le N$ in succession. Write $v=v_1+v_2$ with both $v_i$ shorter by rounding $v/2$. Every mixed output $D U^{-j}P^2 v$ is bounded in rank by operating on $U^{-j}P^2v_1,U^{-j}P^2v_2$. The pure output was just bounded, so the rank equality for a split bounds the predecessor. This completes the induction. Since $P^2$ is onto $L_0$, the maximum is attained as claimed.

On the set $C$ of labels of rank at most $\rho$ take the reading $f$ equal to the positive weights at $\rho$, zero below. It conserves every operated total there, and $C$ is closed under the gate. Every $D z$ for $z\in\Lambda$ lies in $C$ by applying the joint operation to its two halves. Define
$$
            g(z)=\sum_D f(Dz)\quad(z\in\Lambda).
$$
On $C$ the split gives $f(z)=f(Uz)+2g(z)$. Comparing a joint operation with the two separate splits gives
$$
               g(z+w)+g(z-w)=2g(z)+2g(w)\qquad(z,w\in C).         \tag{6}
$$
This is valid even if $z\pm w$ are outside $C$. In particular $g$ is a nonnegative quadratic form on each half lattice by polarization. One of these forms is nonzero. Otherwise the two surjective mixed projections force $f=0$ on both halves, contrary to attainment of $\rho$.

## Limits on the mixed images

For $S=X,Y,Z_1,\ldots,Z_4$ the set $C$ contains a full lattice in $S$ by the mixed image observation. Shrink it to $L_S=n(\Lambda\cap S)$ for some positive integer $n$, so it is stable under $U$. On $L_S$, (6) gives a nonnegative real quadratic form $g_S$, extended to the realification by polarization. The split implies
$$
                          2\sum_{k\ge0}g_S(U^k z)\le f(z)
                                  \quad(z\in L_S).
$$
In particular $g_S\circ U^k\to0$ as forms by testing a basis and pair sums. The form $g_S$ annihilates the whole expanding block, by testing on inverse iterates there and using positivity for the cross terms. Thus it depends only on $\tau$.

Each $S$ has a mixed map preserving it and acting there by a nonzero scalar $\gamma$, either $\lambda$ or $b\lambda$. For $z\in S$ over $K$ and every sufficiently divisible positive integer $n'$ put $z'=n'z$. Then $z',\gamma^{-1}z'\in L_S$, so
$$
              f(U^k z')\le g_S(U^k\gamma^{-1}z')\longrightarrow0.
$$
Consequently $f(n'z)/(n')^2$ equals the fixed quadratic form
$$
                        p_S(z)=2\sum_{k\ge0}g_S(U^k z)             \tag{7}
$$
at $\tau$. In particular this controls the rank-one image in $X$ as well.

On $W$ we have the bound
$$
      0\le f(n'(v,v))/(n')^2\le g_X(\lambda^{-1}v,0)
                    \le C_1 Q(v)
$$
for all sufficiently divisible $n'$ by using the first map of a pair in (3) on $X$. Take a common subsequence of $n'=l!$ along which the left reading converges for **every** $v\in V$ over $K$, by countability. Call its limit $p(v)$ and use $\widetilde p$ on the union of the images for this function on $W$ and the forms (7) elsewhere. They agree on overlaps since they are limits of the same readings. Define
$$
                 q(z)=\sum_D\widetilde p(Dz)\quad(z\in M).
$$
It restricts to $g_S$ on each of the above $S$, by taking the same limits on divisible multiples, and is nonzero on at least one half.

## Separating all pairs by differences

For each $i$ put
$$
                 F_i(v)=p(\lambda v)+p(\lambda T_i v).
$$
Take (6) on the two halves, scale by $n'$ and pass to the limits after division by $(n')^2$. All first- and second-row contributions to $q$ are quadratic. It follows that
$$
                \sum_i\left(F_i(x+t_i y)+F_i(x-t_i y)\right)
                         \quad\text{is quadratic in }(x,y).       \tag{8}
$$
Furthermore $0\le F_i(v)\le C_2 Q(v)$ by the upper bound and the isometries.

Here is why each $F_i$ itself must be quadratic. Fix one of the $2d$ slopes, say $s=t_i$. For every other slope $r$ take a finite difference in the direction $(-r h,h)$ on the two arguments of (8), choosing $h\in V$ independently at each step. This kills the summand of slope $r$. On slope $s$ it takes a difference of arbitrary increment $(s-r)h$. The $2d-1\ge3$ differences kill the quadratic right side. Thus every iterated difference of order $2d-1$ of $F_i$ vanishes on the rational vector space $V$.

Such a function is an ordinary polynomial in rational coordinates. Indeed in any rational basis, on each grid $(1/n)\mathbb Z^{\dim_{\mathbb Q}V}$ vanishing of the repeated coordinate differences gives polynomial interpolation of degree at most $2d-2$ in each coordinate. The one-variable recurrence propagates the interpolation in both directions. Interpolating in all coordinates in succession gives the assertion on that grid. The grid polynomials agree on the integer lattice, hence agree identically. Finally $0\le F_i(v)\le C_2 Q(v)$ on all rational vectors forces homogeneity of degree two by scaling along each rational ray to zero and to infinity. By density the resulting real quadratic form is nonnegative and bounded by $C_2 Q$ on the realification. In particular it factors through $\tau$.

Substitute $\lambda^{-1}v$ in $F_i$. We have proved
$$
                    p(v)+p(T_i v)=Q_i(v)                          \tag{9}
$$
with quadratic forms $Q_i$ at $\tau$. No homogeneity of $p$ was used.

## An odd relation forces the surplus to disappear

Suppose there is an odd product equal to the identity. Equation (9) also holds for $T_i^{-1}$ after precomposition of its right side by $T_i^{-1}$. Iterating around the word expresses $2p$ as an alternating sum of pulled-back quadratic forms. Thus $p$ is quadratic, as is $q$ on all of $M$.

Set
$$
                       H=2\sum_{k\ge0} q\circ U^k .
$$
This nonzero positive semidefinite form converges at $\tau$. On the periodic spaces $S$ it equals $p_S$ by (7). On $W$ the split, telescoped for any fixed number of steps on the divisible multiples and then passed to the limit, gives
$$
                           p(v)\ge H(v,v).
$$
Indeed those multiples lie in $C$ by the mixed image observation, and the last pure reading is nonnegative. The inequality holds as forms by density. The difference vanishes on each $e_j$ because $(e_j,e_j)\in Z_j$. A nonnegative quadratic form vanishing on a basis is zero. Therefore $\widetilde p=H$ on every mixed image.

Now $q=\sum_D H\circ D$ and $H-H\circ U=2q$, contradicting (4). An odd relation precludes every law. This proves the reduction, including both directions on actual lists.

Finally, nonexistence for arbitrary input gates is recursively enumerable by the [finite integer balance certificate](2026-12-26-ranks.md#the-certificate-and-the-representation). The parity lemma and the preceding construction reduce a recursively enumerable complete set to nonexistence. This proves the claimed completeness. $\square$

The construction uses multiple kernels over the same moving image. It leaves open a decision for a **single** common kernel and image under the hypotheses of the [relative powers problem](relative-powers.md#an-exact-test-when-the-relative-maps-change-shape). A general decision allowing singular mixed maps would have to include (3), where the obstruction already occurs with the kernels and image spaces held fixed.
