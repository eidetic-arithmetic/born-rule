# A finite decision for a hyperbolic return

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [General central powers](2026-12-26-central.md#the-result) · [Copying one label](2026-12-26-central-copies.md#global-uniqueness-with-quadratic-readings-available)

## Decision and arithmetic criterion

Consider the single integer gate
$$
   (x,y)\longmapsto
       \big((D(x+y),D(x-y))_{D\in\mathcal P},Ux,Uy\big)
$$
on a nonzero lattice $\Lambda$ with the [list axioms](2026-12-26-all-paired.md#the-gate-and-the-criterion). Let $U$ be nonsingular with no eigenvalue of complex modulus one. Assume $T=U^s$ commutes with every $D$ for some positive integer $s$. No commutation between the mixed operators is imposed. Write $n=\operatorname{rank}\Lambda$, $V=\mathbb Q\Lambda$ and
$$
     A=\mathbb Z[U,\mathcal P]\subseteq\operatorname{End}(\Lambda),
     \qquad L_x=Ax,\qquad L_x[1/T]=\bigcup_{j\ge0}T^{-j}L_x .
$$
The ring $A$ includes the identity. Use the following finite list of matrices, deleting all singular matrices:
$$
             \mathcal G=\{U^a D:0\le a<s,\ D\in\mathcal P,\ \det D\ne0\}.
$$
For a prime $p$ write $A_p=\mathbb Z_p\otimes A$. For $G\in\mathcal G$ put $d_G=|\det G|$ and $b_G=n\lceil\log_2 d_G\rceil$.

**Theorem.** There is a finite algorithm to distinguish zero, one and more than one probability law on all lists. In the last case two labels suffice to distinguish two laws. In the unique case the probabilities on any specified list are effectively computable as real algebraic numbers.

Use [the central power test](2026-12-26-central.md#the-result) for existence. For uniqueness require **both** of the following.

1. The conserved positive semidefinite forms give exactly one nonzero ray on every nonzero invariant rational subspace.
2. There is **no** assignment to each $G\in\mathcal G$ of a prime $p(G)\mid d_G$ such that, for each prime used, a single vector $x_p\in\mathbb Q_p^n$ satisfies
   $$
         T^{b_G}G^{-1} x_p\notin A_p x_p
          \qquad\text{for all }G\text{ assigned to }p .           \tag{1}
   $$

An empty family admits the empty assignment, so it fails test 2. One unimodular $G$ already precludes any assignment. Notice the common vector when several operators use the same prime. Even where every operator has a bad direction, they need not share one.

The first test uses the [finite cone procedure](2026-12-26-paired-decision.md#removing-one-layer-at-a-time) with the present conserved form equation. Its reduction to simple heads is a statement about the cones alone. The second test uses integer matrix arithmetic and [decidability over $\mathbb Q_p$](../../exponential-orbits/index-arithmetic.tex#L286-L302). Indeed $A$ has a finite integral basis, found by closing under multiplication by the generators until the increasing chain in the finite free abelian group of matrices stabilizes. Membership in $A_p x_p$ just has one unknown in $\mathbb Z_p$ per basis vector.

## What the local test detects

We claim that test 2 is equivalent to
$$
          \forall x\in V\setminus\{0\}\quad
                x\in \bigcup_{G\in\mathcal G} G L_x[1/T].             \tag{2}
$$
Moreover adding all the omitted singular $G=U^aD$ to this union makes **no difference to the universal condition**.

For an invertible $G$ write $y=G^{-1}x$. Then $d_G y\in L_x$ by the adjugate polynomial in $G$. On the finite group $d_G^{-1}L_x/L_x$ multiplication by $T$ is an endomorphism. The ascending kernels of its powers strictly increase until they stabilize, so the union is reached by exponent $b_G$ since the order is at most $d_G^n$. Thus
$$
   y\in L_x[1/T]\quad\Longleftrightarrow\quad
   T^{b_G} y\in L_x\quad\Longleftrightarrow\quad
   T^{b_G} y\in A_p x \quad(p\mid d_G).
$$
The last step is the ordinary integral lattice test prime by prime. This proves that a failure of (2) supplies an assignment.

Conversely the failure of each local membership in (1) is open. Indeed the successful set is closed by compactness of the coefficient tuples in $\mathbb Z_p$. Thus simultaneous local failures can be realized on one rational vector by weak approximation. This vector can avoid all the proper rational images of the omitted singular matrices, even if no prime was used. For example also impose an open real box missing those images and zero. After common scaling we have an integer vector failing the enlarged union too. This proves the claim. It already proves necessity for generating every singleton: the last mixed operation in any expression for $x$ must have output in that enlarged union, since $U^{-1}=T^{-1}U^{s-1}$ and $T$ commutes with every letter.

## Bounded digits in both directions

We use an elementary consequence of the spectral hypothesis. For every integer $m$,
$$
             m I=\sum_{|i|\le C\log(2+|m|)} a_i T^i,
             \qquad a_i\in\mathbb Z,\qquad |a_i|\le C,                 \tag{3}
$$
where $C$ depends only on $T$. This applies to nondiagonalizable matrices too.

Indeed let $f$ be the characteristic polynomial of $T$. Its reciprocal function $1/f(z)$ is analytic on an annulus containing the unit circle. Its real Laurent coefficients $b_i$ satisfy $|b_i|\le C_0 \rho^{-|i|}$ for some $\rho>1$ by integration on two circles in the annulus. Round each $m b_i$ to a nearest integer and call the resulting Laurent polynomial $B$. The support bound holds by exponential decay. The coefficients of $m-fB$ are integers bounded by $\|f\|_1/2$, by multiplying the rounding error by $f$. Now evaluate at $T$. This proves (3) by Cayley–Hamilton. For this proof of existence no numerical rounding routine is required. A finite representation can also be found by enumeration and exact verification.

## A complete tree with very few occupied leaves

Assume (2) and fix any nonzero $x\in\Lambda$. For each $h$ one can take a word $P=G_1\cdots G_h$ of length $h$ from $\mathcal G$ with
$$
                              P^{-1}x\in L_x[1/T].
$$
Indeed choose $G_1$ by (2), then apply the same condition to $G_1^{-1}x$ and so on. If $z\in L_x[1/T]$ then $L_z[1/T]\subseteq L_x[1/T]$ by centrality. No single letter or periodic word has been assumed to work throughout this process.

Apply the finite group bound again, this time to $P$. Since $|\det P|\le C_1^h$, we have
$$
                  T^b P^{-1}x\in L_x,\qquad b=O(h+1).
$$
In a fixed integral basis of $L_x$ the coordinates of this vector are at most $\exp(O_x(h+1))$ in absolute value. Indeed the norm of the vector has this bound by multiplying the operator norms of the fixed inverses and of $T$. The coordinate map on the real span of the fixed lattice is bounded. Each basis vector is a fixed integral combination of word images $W x$ with $W$ in the original letters. By (3) it follows that
$$
                   P^{-1}x=\sum_{\ell=1}^{O_x(h+1)}
                          \pm T^{j_\ell}W_\ell x .                  \tag{4}
$$
The powers include the factor $T^{-b}$. All operators in this equality are applied in their displayed order.

Take $h$ so large that the number of terms is at most $2^{h-1}$. Use a complete binary tree with levels labelled by $G_1,\ldots,G_h$ from the root down. At every node use its mixed operation followed by its prescribed power of $U$. In each bottom pair put zero on the left and at most one term of (4) on the right. Use addition or subtraction to supply its sign. Use additions above the bottom pairs. A term $T^j W x$ with no mixed letter in $W$ is just a raw label. Otherwise it is generated by unary operations against zero. Thus every pair respects the [distinct-position condition](2026-12-26-central-copies.md#a-criterion-for-a-prescribed-list), even for this **one** starting occurrence of $x$. The tree gives $P(P^{-1}x)=x$. We have proved
$$
             \text{test 2}\quad\Longleftrightarrow\quad
             \forall x\in\Lambda\setminus\{0\},\quad x\in E((x)).
$$
Negative powers in this expression are implemented by the scheduling proof of the cited list theorem.

## Completing the decision

When every nonzero rational invariant space has a nonzero conserved positive form, [the two-label criterion](2026-12-26-central-copies.md#global-uniqueness-with-quadratic-readings-available) gives exactly the asserted equivalence. A unique normalized reading on a list can be computed by real algebraic sampling on the rational invariant span.

Suppose instead that a law exists and some such space $M$ has no nonzero form. The central power theorem on $M$ forces a passing place on a simple quotient. It is finite since $T$ has no eigenvalue on the unit circle. The [two weights at a finite place](2026-12-26-periodic-places.md#how-to-see-distinct-laws) give two laws on projected lists. The same proof applies since $t$ is a unit there. To distinguish the orbits of $x$ and $m x$ on the simple quotient choose a rational prime $m$ away from the residue characteristic and the prime divisors of the absolute norm of $t$. An equality $U^j x=m x$ would give $t^j=m^s$ and contradict the field norms. Clear common denominators after lifting the pair. Use these weights on lists in $M$ with nonzero projection and keep an existing global rule elsewhere. Since $U$ is invertible, the switch respects all operations. This proves nonuniqueness and completes the theorem. $\square$

All tests concern the specified gate, with no bound on the allowed number of operations in a list experiment. A failed local test has an integral witness by the open-set argument. The backward construction uses the test for **all** labels. Checking membership only at one chosen label does not justify the second inverse step.
