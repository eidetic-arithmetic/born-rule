# Hyperbolic returns with partial reduction at finite primes

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Existence for nonsingular returns](2026-12-26-noncentral-existence.md#the-decision) · [Automorphisms](2026-12-26-noncentral.md#an-exact-uniqueness-decision-without-commutation) · [Mixed-path theorem](2026-12-26-external.md#the-part-of-the-law-forced-by-infinitely-many-mixed-outputs)

## Decision on the unit summands

On a nonzero lattice $\Lambda$ take the integer gate
$$
       (x,y)\longmapsto ((D(x+y),D(x-y))_{D\in\mathcal P},Ux,Uy)
$$
with the [actual list axioms](2026-12-26-all-paired.md#the-gate-and-the-criterion) and a nonempty finite mixed family. Write $V=\mathbb Q\Lambda$, $n=\dim V$. Suppose $U$ is nonsingular and hyperbolic, meaning that no complex eigenvalue has modulus one. Call the mixed maps invertible when they are invertible over $\mathbb Q$.

Let $q$ be the least common multiple of the absolute determinants of the invertible mixed maps, with empty value one. For $p\mid q\det U$ split
$$
             V_p=\mathbb Q_p\otimes V=E_p\oplus N_p
$$
into the unit and strictly contracting spaces of $U$. Write $e_p$ for the projection onto $E_p$ along $N_p$. It belongs to $\mathbb Z_p[U]$. Indeed the characteristic polynomial factors modulo $p$ as a power of $X$ times a polynomial with unit constant term. Lift the coprime factors and use their Bézout projectors. In particular the splitting is integral on every $U$-stable lattice. For $p\nmid\det U$ we have $E_p=V_p$.

Use the following local hypotheses at $p\mid\det U$.

* **(E)** Every invertible mixed map preserves $E_p$.
* **(N)** Every mixed map, including the singular ones, preserves $N_p$.

Neither hypothesis requires commutation on either summand. Both are automatic when $U$ is nilpotent on reduction at each prime dividing its determinant. They also hold when a positive power of $U$ commutes with every mixed map.

Write $\widehat U_p=U|_{E_p}$ and $\widehat D_p=e_p D|_{E_p}$. Form the unital order
$$
          C_p=\mathbb Z_p[\widehat U_p,(\widehat D_p)_{D\in\mathcal P}].
$$
Under either local hypothesis an invertible $D$ gives an invertible $\widehat D_p$ by triangularity. Ignore a zero space in all membership conditions.

**Theorem.** Suppose (E) and (N) hold. There is exactly one law if and only if both tests pass.

1. On every nonzero invariant rational space there is a single nonzero ray of positive semidefinite real forms solving
   $$
                     H(x)=H(Ux)+2\sum_D H(Dx).
   $$
2. For each tuple $(v_p\in E_p)_{p\mid q}$ there is **one** invertible mixed map $D$ and **one** integer $a\ge0$ with
   $$
       (\widehat U_p^{\,a}\widehat D_p)^{-1}v_p\in C_p v_p
                     \qquad(p\mid q).                              \tag{1}
   $$

Both tests are finite decisions. Test 2 alone is equivalent to copying from every singleton in the [side-branch criterion](2026-12-26-external.md#a-gate-test-using-just-one-starting-label). If it fails, any existing law admits a second law distinguished on a pair. If it passes, all possible probabilities on a list are given by normalized conserved forms on its rational invariant span, assuming a global law exists. In the unique case the probabilities are computable real algebraic numbers.

With at least one invertible mixed map the [existence decision](2026-12-26-noncentral-existence.md#the-decision) therefore gives a zero, one or multiple law decision. With only singular maps uniqueness is impossible for any nonsingular $U$, without (E), (N) or hyperbolicity. This last assertion leaves existence separate.

The two local hypotheses have **different uses**. Under (N) alone a failure of (1) already gives the obstruction. Under (E) alone success already gives copies. In the latter direction one may even restrict (1) to a subfamily of invertible witnesses preserving all the $E_p$, provided at the primes used for the order computations one works with this subfamily for inverses. The other mixed letters still enter $C_p$.

## Finiteness and the obstruction

The [finite cone procedure](2026-12-26-paired-decision.md#executing-the-algorithm) uses just the indexed letters in the displayed form equation. First check availability of forms on every invariant space by [successive rational kernels](2026-12-26-invisible-labels.md#deciding-whether-a-list-law-exists), then test for two rays.

For (1) we may use one common period $r>0$ for $a$. Indeed $\widehat U_p$ is a unit in $C_p$ by Cayley–Hamilton. Also $q\widehat D_p^{-1}\in C_p$, since both diagonal blocks of the integral triangular matrix for $D$ have integral determinants. Take $\widehat U_p^r-1\in q C_p$ for every $p\mid q$. It suffices to take a common multiple of the orders of the unit groups of
$$(\mathbb Z/p^{v_p(q)}\mathbb Z)[X]/(f_p(X)),$$
where $f_p$ is the unit factor of the characteristic polynomial, reduced to the indicated precision. Take $r=1$ for $q=1$. The membership is then periodic even for negative exponents. Thus only $G=U^aD$ with $0\le a<r$ enter the test.

All the local assertions are first-order over $\mathbb Q_p$, including the hypotheses. One may specify the lifted monic factors by their product and reductions, specify the projectors by Bézout, and use finite order generation. For instance, enumerate words of increasing length in the projected letters until their $\mathbb Z_p$-span is closed under multiplication by each generator. Termination follows from the ascending chain condition in a finite free module of integral matrices. For failure, assign each of the finitely many $G$ to a prime dividing $q$ where its membership fails, using one vector per prime. This gives the required finite tests by [decidability over $\mathbb Q_p$](../../exponential-orbits/index-arithmetic.tex#L286-L302).

Assume (N). For a list $B=(b_i)$ put
$$
                L_p(B)=\sum_i C_p e_p b_i\qquad(p\mid q).
$$
These lattices in their spans are unchanged by a gate. Projection intertwines every letter by (N), and the pure outputs recover the old projected inputs using $\widehat U_p^{-1}\in C_p$. Define $R(B)\subset V$ to include the following two sets.

* All $U^j D V$ for singular $D$ and $j\in\mathbb Z$.
* All $z$ such that $(\widehat U_p^{\,a}\widehat D_p)^{-1} e_p z\in L_p(B)$ simultaneously for $p\mid q$, for some one invertible $D$ and one $a\in\mathbb Z$.

Take their union. Every new mixed occurrence lies in $R(B)$, and membership is constant on $U^{\mathbb Z}$-orbits. Thus the multiset of orbits outside $R(B)$ is unchanged, including multiplicities.

If (1) fails, choose $x\in\Lambda$ with $x\notin R((x))$. Here are the details. The finitely many local failures are open in $v_p$ by compactness of $C_p$, so they persist on choosing a rational $x$ with $e_p x$ sufficiently close to each $v_p$. Simultaneously avoid all the singular images by the [extra-prime argument](2026-12-26-noncentral.md#the-finite-test-and-a-missing-orbit). For each singular $D$ choose a fresh split prime away from $\det U$ and a primitive integral row annihilating $DV$. On a Jordan chain modulo that prime use the first vector detected by the row. Each integer power of $U$ on that vector has nonzero pairing with the row, since the eigenvalue is a unit and earlier vectors are annihilated. Impose those residue conditions by weak approximation, avoiding zero as well. Clearing a common denominator preserves all the exclusions by homogeneity.

No side branch can produce the desired copy since it has already entered $R((x))$. On lists with outside occurrences give them arbitrary positive weights on their orbits and normalize just those occurrences. Elsewhere retain any existing rule. This is a law by the invariant multiset. In $(x,mx)$ take a rational prime $m\nmid q\det U$. The $L_p$ are unchanged and $m$ is a unit at every tested prime, so both entries are outside. The orbits differ. A positive power of $U$ cannot have eigenvalue $m$ by its determinant, or $1/m$ by integrality. Varying the two weights distinguishes two laws. If every mixed map is singular this argument uses only the first set in $R(B)$ and no local hypothesis.

## Starting with many mixed steps

Assume (E) and (1) for the rest of the proof. Write
$$
             A=\mathbb Z[U,\mathcal P],\qquad A_p=\mathbb Z_p\otimes A,
$$
and let $I$ be the additive span of all forward words containing a mixed step. This is a two-sided ideal containing $q A$ by Cayley–Hamilton for any invertible mixed map. Such a map exists by (1), even for an empty tuple of primes.

We claim that for some fixed $m\ge1$,
$$
                              U^m\in I.                            \tag{2}
$$
For $p\mid q$ the projected order acts on $E_p$ through $e_p A_p e_p$, since any projected product can be written with projections inserted between the letters. By (1), each $v\in E_p$ has $v\in I_p v$, where $I_p=\mathbb Z_p\otimes I$. Indeed the chosen inverse gives a vector in $C_p v$, and applying the chosen $U^aD$ gives $v$ by (E). The assertion also holds with the operator in $e_p I_p e_p$. Start at $e_p$ and kill the images of a basis of $E_p$ successively by multiplying on the left by $e_p-b$ with $b\in e_p I_p e_p$ fixing the current image. Earlier zeros persist. The final operator is zero and congruent to $e_p$ modulo $I_p$. Thus $e_p\in I_p$.

Now $U^m(1-e_p)\to0$ in $A_p$ by contraction and equivalence of norms on its rational span. Hence $U^m\in I_p$ for sufficiently large $m$, since $q A_p\subset I_p$. At every other prime $I_p=A_p$. Integral lattice membership proves (2).

Raise (2) to the $h$th power and use the [short lattice generating argument](2026-12-26-noncentral.md#enough-disjoint-paths-at-the-beginning). We obtain
$$
            U^{mh}=\sum_{i=1}^{O(h+1)} c_i W_i,\qquad
                    |c_i|\le\exp(O(h)),                            \tag{3}
$$
where each forward word has at least $h$ mixed steps and length $O(h)$. Indeed the products in the expanded expression have entries bounded by $\exp(O(h))$. Independent columns in the space of matrices give index at most $\exp(O(h))$ in their saturation by a maximal minor. Adjoin products enlarging their span over $\mathbb Z$ until all are included, at most $O(h)$ enlargements. Reduce the coefficients of the new products modulo the initial index and use Cramer's rule for the others. All constants depend only on the gate.

## A long inverse on the unit summands

Fix $0\ne x\in\Lambda$ and put $x'=U^{mh}x$. Let $s=C h$ with a large positive integer $C$. We will find a product $P=G_1\cdots G_h$ from the finite list with
$$
                            P^{-1} U^s x'\in A x'.                 \tag{4}
$$
At primes dividing $q$ start at $v_p=e_p U^s x'$. Apply (1) to these vectors simultaneously, and repeat on the resulting tuple. The successive cyclic $C_p$-modules are nested. By (E) all these inverse steps are the actual restrictions of $G_i^{-1}$ to $E_p$. Therefore
$$
                      P^{-1} U^s e_p x'\in C_p e_p x'
                                                \subset A_p x'.
$$
At $p\mid\det U$ with $p\nmid q$ the same inclusion holds without a test, since all the chosen $\widehat D_p$ are units in $C_p$.

Let $d=|\det P|\le\exp(O(h))$. Its prime divisors lie among those of $q\det U$, and $dP^{-1}\in A$ by Cayley–Hamilton. At each such prime we may choose $C$ large enough, independently of the inverse choices, that
$$
                      U^s(1-e_p)\in d A_p.
$$
Indeed $U^n$ on the contracting integral summand gains at least one power of $p$, and passage from the ambient matrix lattice to $A_p$ costs a fixed index in its saturation. This proves (4) at each such prime on adding the contracting part. At other primes $P^{-1}\in A_p$. This proves (4) integrally.

## Rounding in a moving kernel

Put $\mathcal A=\mathbb R\otimes A$, let $e$ be the unstable real spectral projection of $U$, and write bars for the quotient by $J=\mathcal A e\mathcal A$. Thus $\|\overline{U^j}\|\ll\exp(-\kappa j)$ for some $\kappa>0$. By the [forward digit lemma](2026-12-26-noncentral.md#forward-digits-in-a-matrix-algebra), any $a\in A$ with $\|\bar a\|\le1$ is a sum of $O(\log(2+\|a\|))$ signed forward words. The proof rounds real expanding preimages to $A$. It needs no integral inverse of $U$.

Write $B=P^{-1}U^s\in\mathcal A$. By (4) take any $a_1\in A$ with $a_1 x'=B x'$. The lattice
$$
                       K=\{b\in A:b x'=0\}
$$
spans the real kernel of evaluation at $x'$. Its covering radius there is $O_x(1)\exp(O(h))$. In a fixed integral basis of $A$ the entries of the evaluation matrix have this bound since $x'=U^{mh}x$. Solve on a maximal nonzero minor, taking each free variable in turn equal to the determinant of that minor and the other free variables zero. The resulting integral kernel vectors span the real kernel and have the same type of bound by Cramer's rule in fixed dimension. Their fundamental parallelepiped suffices, with no saturation requirement.

For an integer $t=C' h$ round $U^{-t}(a_1-B)$ in this real kernel to $b\in K$. This uses only a real inverse. Then
$$
                 a=a_1-U^t b = B+U^t\varepsilon\in A,\qquad
                 ax'=Bx',\qquad
                 \|\varepsilon\|\le O_x(1)\exp(O(h)).
$$
In particular
$$
       \|a\|\le O_x(1)\exp(O(h+s+t)),\qquad
       \|\bar a\|\le O_x(1)\exp(O(h))
                         \big(\exp(-\kappa s)+\exp(-\kappa t)\big).
$$
Here the first decay comes from $B=P^{-1}U^s$, with $\|P^{-1}\|\le\exp(O(h))$, and the second from the correction on the left. The rates hidden in the $O(h)$ of the second estimate are independent of $C,C'$. Choose these constants large enough for (4), to have $s$ exceed all the lengths in (3), and to ensure $\|c_i\bar a\|\le1$ for every $i$ and sufficiently large $h$.

Apply the digit lemma to $c_i a$ and substitute (3). We have
$$
           P^{-1}U^{s+mh}x=a x'
               =\sum_{\ell\le O_x(h^2)}\pm B_\ell W_{i_\ell} x       \tag{5}
$$
for forward words $B_\ell$. The long delay $mh$ was placed on the **input** of the lift. This accommodates the many initial mixed steps in (3) without moving a return through any mixed letter.

## Paying for the copy

Take $h$ so large that the count in (5) is at most $2^{h-1}$. Split the original occurrence against zero through its pure path to $U^{s+mh}x$. Obtain the indicated words on the side branches. Each $W_{i_\ell}$ acts first in time, leaves the pure path before its endpoint, and has at least $h$ mixed steps. Assign each requested word a distinct binary string of colors on its first $h$ mixed steps. The two copies at each mixed split allow these choices, and a prefix conflict would imply equal strings. Thus the union of the split paths supplies disjoint occurrences.

Use the [binary addition tree](2026-12-26-noncentral.md#the-actual-experiment) with $G_1,\ldots,G_h$ from root down. Each $G_i=U^aD$ means a mixed operation followed by $a$ pure steps. Each bottom pair can take one term on the right against zero on the left, with the required sign. Add at higher nodes. The output is $P$ applied to (5), exactly the preserved pure occurrence's label. All operations producing this second copy used only the side branches and fresh zeros.

The [side-branch theorem](2026-12-26-external.md#a-gate-test-using-just-one-starting-label) now gives the full quadratic reading, since repeating such a segment halves the possible pure mass each time. The rational invariant span of any list is unchanged by a gate, using nonsingularity of $U$ and the pure outputs. Any nonzero conserved positive form on that span has positive total on every generating list because its kernel is invariant. Thus every normalized reading works on that whole span class. If a global law exists it may be retained elsewhere. Nonproportional forms distinguish a pair by [the pair argument](2026-12-26-all-paired.md#extending-the-choice-and-testing-pairs). Conversely availability on every span and a single ray there give exactly one law. This completes the proof. $\square$

The obstruction uses only projected mixed outputs. If the contracting space leaks into the unit space, the projected lattice can change at a gate. In the other direction, if an inverse sends a unit vector partly into the contracting space, the next inverse pure power can amplify that component. The long initial delay controls the original contracting error and need not control a newly created one.
