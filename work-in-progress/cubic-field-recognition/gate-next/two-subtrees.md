# Two subtrees suffice when one local direction contracts

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [The gate and its probabilities](2026-12-26-external.md#the-part-of-the-law-forced-by-infinitely-many-mixed-outputs) · [Unit spaces](partial-fitting.md#decision-on-the-unit-summands) · [Checks](check_two_subtrees.py)

## The decision

Take a nonzero lattice $\Lambda$, $V=\mathbb Q\Lambda$, $n=\dim V$. Use the single integer gate
$$
       (x,y)\longmapsto ((D(x+y),D(x-y))_{D\in\mathcal P},Ux,Uy)
$$
and the [list axioms](2026-12-26-all-paired.md#the-gate-and-the-criterion). The pure return $U$ is nonsingular and has no complex eigenvalue of modulus one. At least one mixed letter $D$ is invertible over $\mathbb Q$. Singular mixed letters are allowed throughout. No invariant local splitting is required.

Set $A=\mathbb Z[U,\mathcal P]$ with identity, $A_p=\mathbb Z_p\otimes A$, $\Lambda_p=\mathbb Z_p\otimes\Lambda$. Write $q$ for the least common multiple of the absolute determinants of the invertible mixed letters. For $p$ in the set $S$ of primes dividing $q\det U$, write $e_p\in\mathbb Z_p[U]$ for the projector onto the unit space $E_p$ along the contracting space $N_p$ of $U$ on $V_p$. Call $p$ partial when both spaces are nonzero.

The following **root condition** is a finite test. For every tuple $v=(v_p\in E_p)_{p\in S}$ put $L_p=A_p v_p$. Require **one** invertible mixed letter $D$ and **one** $a\ge0$ such that
$$
                D^{-1} U^{-a} v_p\in L_p\qquad(p\in S).              \tag{1}
$$
The index in $L_p$ matters, including when its rational span is proper. There is no projection following the inverse.

**Theorem.** Apply the finite [two-subtree test](#which-two-subtrees-can-fill-the-lattice) below. When it passes, (1) implies copying every singleton from its side branches. The converse holds whenever a law exists. The test passes automatically if there is at most one partial prime and there $\dim_{\mathbb Q_p}N_p=1$.

For the decision on laws assume in addition that at each partial prime at least one of the following holds.

* $1\in A_p U+\sum_D A_p(2D)$.
* $A_p v=\Lambda_p$ for every primitive $v\in e_p\Lambda_p$.

Then **zero, one or multiple laws are decidable**. Use the [existence decision](2026-12-26-noncentral-existence.md#the-decision). Uniqueness holds precisely when (1) passes and on every nonzero invariant rational space there is exactly one nonzero ray of positive semidefinite real forms with
$$
                       H(x)=H(Ux)+2\sum_D H(Dx).                   \tag{2}
$$
The extra hypotheses at partial primes are used only to deduce multiple laws from failure of (1) when a law exists. The forward copying assertion does not use these extra hypotheses. With (1) and the subtree test, the full set of probabilities for any specified list, assuming global existence, is given by normalized forms on its invariant rational span.

For finiteness, the first extra test is module membership, and for the second it suffices to test all nonzero residues in $e_p\Lambda_p/p e_p\Lambda_p$ by Nakayama's lemma. For (1), $qD^{-1}\in A$ by Cayley–Hamilton. On $E_p$, $U^{-1}$ is a polynomial in $U$ over $\mathbb Z_p$. Use the [common period](partial-fitting.md#finiteness-and-the-obstruction) $r\ge1$ with
$$
                  (U^r-1)e_p\in q A_p\qquad(p\in S).
$$
The membership in (1) is periodic in $a$ also for negative $a$. Thus one may equally use $U^j$ for $0\le j<r$. Test the finitely many choices using [separate local fields](partial-orbits.md#following-the-inverse-through-several-local-spaces) and an integral basis of $A$, and use the [finite cone decision](2026-12-26-paired-decision.md#executing-the-algorithm) for (2).

## Which two subtrees can fill the lattice

Take all simultaneous types consisting, at each $p\in S$, of the vector space
$$
                   \ell_p=L_p/pL_p
$$
and the actions on it of $U,e_p$ and the mixed letters. Use reduction in $L_p$ itself. There are finitely many types since the local ranks are at most $n$. Realizability of each type is decidable over the local fields. Quantify $v_p=e_p v_p$ and independent vectors in $L_p$ generating it, testing that they span all the images of $v_p$ under an integral basis of $A$ with $\mathbb Z_p$ coefficients. Test the prescribed matrices modulo $p$ in these bases. Include rank zero.

For each realizable simultaneous type start with $(e_p\ell_p)_p$ carrying a true flag. Close this finite collection of tuples of subspaces with flags under
$$
               M\mapsto U M,\qquad (M,N)\mapsto D(M+N).
$$
Operations are componentwise with **the same letter** at all primes. At $U$ keep the flag. At $D$ set it true if $D$ is invertible over $\mathbb Q$ and at least one incoming flag is true. Retain both possibilities if both occur for one tuple.

**Two-subtree test.** For every type there must be two members $M,N$, repetitions allowed, such that $M_p+N_p=\ell_p$ for all $p$ and at least one flag is true.

Indeed these are precisely the possible images of trees with independent inputs in $e_p L_p$, reduced modulo $pL_p$. The flag records whether at least one path has nonsingular product in characteristic zero. Keep a witnessing tree for each member. By Nakayama the sum of the two actual images is $L_p$ at every $p$. Prepend the step $D$ of (1) with these two children, then $a<r$ steps of $U$. It follows that from a **fixed finite menu** one can choose for each tuple $v$ a tree with leaf words $W_i$, root letter on the left, satisfying
$$
           v_p\in\sum_i W_i e_p A_p v_p\quad(p\in S).                \tag{3}
$$
Every leaf has a mixed step and at least one leaf has a nonsingular word. That leaf may be indispensable in the sum.

At a nonpartial prime the initial member already fills $\ell_p$, as $v_p=0$ if $E_p=0$. At a single partial prime, if $(1-e_p)L_p$ has rank one, some word $W$ applied to $e_p L_p$ must project onto $(1-e_p)L_p$ modulo $p$, since the words on $v_p$ generate $L_p$. Use the initial member and the word $W$ applied to it, duplicating the child at every mixed step. Rank zero needs only the initial member. This proves the automatic case. The same argument works over a finite extension of $\mathbb Q_p$ when the letters are linear over it, $N_p$ is one-dimensional over it and every $L_p$ is stable under its valuation ring. In that case first obtain equality of the actual sum by reduction modulo the uniformizer, then reduce modulo $p$.

More generally if a single mixed letter $F$, possibly singular, gives $\sum_{j=0}^{n} F^j e_p L_p=L_p$ simultaneously at all primes, take $e_p L_p$ and a tree for the positive powers. Nest the sums as $F(e_p L_p+F(e_p L_p+\cdots))$. Use a duplicate at the bottom. The first member supplies the flag.

## Correct the error on a used path

In fact (3) with the stated path conditions alone suffices for copies. This strengthens the [branching test](branching.md#a-finite-branching-test), which needs a separate unused nonsingular leaf.

For every $v_p\in E_p$ we have $v_p\in I_p v_p$, where $I$ is the ideal of words with a mixed step. The [basis elimination and short product argument](partial-fitting.md#starting-with-many-mixed-steps) gives a fixed $m\ge1$ and
$$
                 U^{mh}=\sum_{j\le O(1+h)}c_j T_j
$$
for each $h\ge1$, with signed integer coefficients of size $\exp(O(h))$, word lengths $O(h)$ and at least $h$ mixed steps in every $T_j$.

Fix $x\in\Lambda$ nonzero and put $x'=U^{mh}x$. Take $s,t$ sufficiently large positive integer multiples of $h$. Start at $v_p=e_p U^s x'$. Iterate (3) on the terminal inputs, simultaneously at all primes, for $h$ levels. These inputs all belong to $e_p A_p x'$ by nesting. At each level follow one nonsingular path inside the preceding chosen path, even for a tuple of zero inputs. Mark the resulting terminal word $P_0$. Thus
$$
           e_p U^s x'\in\sum_i P_i e_p A_p x'\quad(p\in S)
$$
with $P_0$ nonsingular, lengths $O(h)$, at least $h$ mixed steps on every path. As in [the pruning argument](branching.md#keep-one-branch-for-the-exact-error), at each prime take generators from the summands modulo $p$ times the sum itself. Keep the union of these at most $n|S|$ leaves and the marked leaf, allowing its coefficient to be zero. This preserves all memberships.

Let $d=|\det P_0|$. Its primes lie in $S$, it is at most $\exp(O(h))$ and $dP_0^{-1}\in A$. At each $p$, $U^t$ maps $e_p A_p x'$ onto itself. Write the terminal inputs as $U^t b_{ip} x'$ with $b_{ip}\in e_p A_p$. Choose $b_i\in A$ lifting these simultaneously modulo $dA_p$, with $\|b_i\|\ll d$. For the multiple in $s$ large enough, $U^s(1-e_p)\in dA_p$ by contraction on the complementary space. Hence
$$
         L=U^s-\sum_i P_i U^t b_i,\qquad Lx'\in dAx'.
$$
Here the sum **includes** the marked leaf, and lattice membership follows at the primes in $S$ as above and at the other primes because $d$ is a unit there. Consequently $C=P_0^{-1}L$ satisfies $Cx'\in Ax'$.

In the real algebra modulo the two-sided ideal of the expanding projector of $U$, denote images with a bar. There $\|\overline{U^j}\|\ll\exp(-\kappa j)$ for $j\ge0$. Both $C$ and $U^t b_i$ have norms at most $\exp(O(h+s+t))$ and barred norms at most $\exp(O(h)-\kappa\min(s,t))$, since the finitely many letter norms and nonsingular inverse norms give exponential bounds for the path products. The [kernel rounding lemma](partial-fitting.md#rounding-in-a-moving-kernel) supplies $a\in A$ with $a x'=Cx'$ and the same bounds up to a factor depending on $x$. Indeed round $U^{-t}(a'-C)$ in the real evaluation kernel at $x'$ for any integral lift $a'$ of $Cx'$, obtaining an integral kernel vector $b$ within $O_x(1)\exp(O(h))$. Take $a=a'-U^t b$. The constants in the $O(h)$ of the barred bounds are independent of the multiples in $s,t$.

Set $a_i=U^t b_i$ except that **$a_0=U^t b_0+a$**. Then
$$
                 U^s x'=\sum_i P_i a_i x'.
$$
Choose the multiples large enough that $\|\overline{c_j a_i}\|\le1$ and all $T_j$ have length less than $s$, for all sufficiently large $h$. The [forward digit lemma](2026-12-26-noncentral.md#forward-digits-in-a-matrix-algebra) expresses each $a_i x'$ as $O_x(h^2)$ signed forward words on $x$, starting in time with a $T_j$.

For clarity about simultaneous capacity, in the pruned tree there are $O(1)$ nodes with two retained children. At every mixed node with only one retained child duplicate that child's subtree. Along every retained path there are at least $k+1$ such duplications with $k=h-O(1)$. Give each signed term a distinct $k$-bit string and use it at the first $k$ duplications down its path. At the next duplication it is alone. Put it on the right against zero and choose the sum or difference to realize its sign. At every higher node take sums. Each term has thus been assigned to a separate input in the duplicated tree. To supply the terms themselves, assign distinct $h$-bit strings at the first $h$ mixed steps of their initial $T_j$ paths **in time order**. This gives [disjoint split leaves](partial-fitting.md#paying-for-the-copy) off the pure path before $U^{s+mh}x$. Both assignments are possible since the total number of terms is polynomial in $h$.

This proves copying, and the [singleton theorem](2026-12-26-external.md#a-gate-test-using-just-one-starting-label) gives the quadratic reading. As $U$ is nonsingular the invariant span is unchanged at each gate. Thus a normalized reading on one span class extends by retaining an existing law elsewhere. This proves the positive assertions. $\square$

## A failed root and a pair of laws

Suppose (1) fails. Scale each nonzero $v_p$ to be primitive in $e_p\Lambda_p$. For each pair $D,j$ with $D$ invertible and $0\le j<r$, choose $p$ with $D^{-1}U^j v_p\notin L_p$. No zero component can witness a failure. By closedness and finiteness, for a sufficiently large $b$ the same exclusions hold with
$$
                       R_p=L_p+p^b\Lambda_p
$$
in place of $L_p$ at all these witness primes. Take $R_p=\Lambda_p$ at unused primes. The exclusions persist with $j$ replaced by any nonnegative integer in its residue class, since the change belongs to $L_p$. Choose $x\in\Lambda$ congruent to $v_p$ modulo $p^{b+v_p(q)}\Lambda_p$ everywhere in $S$. Then for every invertible $D$ and $j\ge0$,
$$
                     D^{-1}U^j x\notin R_p\quad\text{for some }p.
$$
Use [additional split primes](partial-fitting.md#finiteness-and-the-obstruction) to avoid every $U^{\mathbb Z} D V$ for singular $D$, while retaining a full lattice coset of choices of $x$.

Suppose first a nonzero positive semidefinite $H$ on $V_{\mathbb R}$ satisfies (2). Choose $x$ in the coset with $H(x)>0$. Every forward descendant lies in each $R_p$, by additivity and $A_p$-stability. Thus a mixed output cannot be $U^j x$ for $j\ge0$.
Nor can it be $U^{-k}x$ for $k>0$, since $H(U^{-k}x)>H(x)$ by the invertible mixed letter preserving $\ker H$ in both directions. Such a label would cost more than the conserved total. Any side copy must have a last mixed ancestor in this orbit. This proves failure of forward copying.

Now impose the extra partial-prime hypotheses. Each $R_p$ satisfies
$$
       Uy\in R_p,\quad 2Dy\in R_p\text{ for all }D
                    \quad\Longrightarrow\quad y\in R_p
                    \quad(y\in\Lambda_p).
$$
Indeed at nonpartial witness primes $U^{-1}\in A_p$. At a partial witness prime the second extra test would make $L_p=\Lambda_p$, so the first must hold and gives the implication. This passes to the combined additive subgroup modulo $\prod_{p\in S} p^b$. The [conserved-total obstruction](partial-orbits.md#excluding-earlier-representatives-by-the-conserved-total) now gives two laws distinguished on a pair, whenever a law exists.

If a law exists and there is no such $H$ on $V$, the [finite-place alternative](2026-12-26-noncentral-existence.md#sufficiency-and-finiteness) supplies a nonzero simple quotient with a local norm preserved by $U$ and strictly contracted by every mixed letter. Any singleton with nonzero projection fails copying by this norm. On lists with positive maximum projected norm one can give its maximizers arbitrary positive weights constant on projected $U$-orbits and normalize there. Use the given law on the kernel. For a nonzero projected label $z$ choose a rational prime $l$ away from that place and $\det U$. Then $z,lz$ have the same norm but different orbits. Indeed an integral positive power of the induced $U$ has neither eigenvalue $l$ nor $1/l$, by its determinant and integrality. This again gives two laws. This completes the proof. $\square$

## A gate where no nonsingular path can be spared

Use the [mixed cubic unit](partial-orbits.md#two-gates-on-six-integer-counters) $\alpha^3=2\alpha^2+1$, $\alpha>1$, $\beta=1/\alpha$, $\mathcal O=\mathbb Z[\alpha]$, $K=\mathbb Q(\alpha)$, $|\tau\alpha|^2=\beta$ at a nonreal place. On $\Lambda=\mathcal O^3$ write $a,b,c$ for the three coordinate vectors. Take
$$
          U=\alpha^6\operatorname{diag}(1,3,3),\qquad
          D=\alpha^4\begin{pmatrix}
          1&0&0\\0&0&3\\1&-1&0
          \end{pmatrix}.
$$
Use $D$ as the only invertible mixed letter. For the singular mixed letters use the following rows, each mapping into a **single** coordinate axis. Write $e_{ij}$ for the matrix units.

* One $\alpha^4(e_{21}+e_{22})$.
* Seven, eight and one copies of $\alpha^4 e_{2j}$ for $j=1,2,3$ respectively.
* One $\alpha^5 e_{ij}$ for each $i=2,3$ and $j=1,2,3$.
* One $2\alpha^6 e_{31}$.

The form $H(x)=\sum_i|\tau x_i|^2$ satisfies (2). In fact the mixed Gram sum at exponent four is $10\beta^4 I$, since the first singular row cancels the off-diagonal entry $-\beta^4$ and the diagonal before the repeated rows is $(3,2,9)\beta^4$. The remaining sum is $2\beta^5 I+4\beta^6 e_{11}$. These give the [same two diagonal identities](partial-orbits.md#two-gates-on-six-integer-counters) as in dimension six.

The rational algebra is the full block lower triangular algebra for $Ka\oplus(Kb+Kc)$. Indeed $U$ supplies the two independent diagonal copies of $K$ by its distinct irreducible cubics, and the exponent-five letters supply the lower rows. Thus the only nonzero invariant rational spaces are $Kb+Kc$ and $V$. A conserved positive form on either vanishes on the expanding real summand by applying $U^{-j}$ there. On the complex summand subtract the form from the least dominating multiple of $H$. The difference is positive semidefinite with invariant nonzero kernel. The real algebra on the complex summand contains all complex lower rows, so the kernel contains the last two coordinates. A form supported on the first coordinate alone cannot be conserved unless zero, since the two possible first-coordinate multipliers have squared moduli summing with multiplicities to $\beta^6+2\beta^4<1$. For instance compare maxima on the unit circle. Thus (2) has exactly the required rays.

The only prime in $S$ is three. The cubic is irreducible modulo three, and $\alpha^6$ generates the residue field since it lies outside $\mathbb F_3$. Hence the powers of $U$ on $a$ span $\mathcal O_3 a$ over $\mathbb Z_3$, where $\mathcal O_3=\mathbb Z_3\otimes\mathcal O$. The singular letters now give $A_3 a=\Lambda_3$. Every unit-space vector has the form $v_3=u a$, $u\in K_3$, and $L_3=u\Lambda_3$. We have $D^{-1} v_3=\alpha^{-4}u(a+b)$. With $F=\alpha^4 e_{21}$ the two subtrees
$$
             D(e_3 L_3+F e_3 L_3),\qquad F e_3 L_3
$$
fill $L_3$, with a true flag on the first. Here $e_3$ denotes the local projector onto $K_3 a$. Thus the law is unique.

Yet no tree for $v_3=a$ passes the [earlier test with a separate reserve](branching.md#a-finite-branching-test). Take any such tree with leaf values in $\mathcal O_3 a$, allowing zero leaves. We claim that whenever an output has first coordinate a unit and third coordinate **exactly zero**, its subtree has exactly one nonsingular path and the leaf on that path is nonzero.

This holds at a leaf and passes through $U$. A singular root has zero first coordinate. At a $D$ root, the sum of the children must have first and second coordinates equal to the same unit. Thus one child has second coordinate a unit. The only way is a singular root with image on $b$, since $U$ and $D$ have second row divisible by three. This child has first and third coordinates zero and contributes no nonsingular path. The other child therefore has first coordinate a unit and third coordinate zero. Induct on that child. This proves the claim, excluding an unused nonsingular path at the target $a$.

In this example a singular branch is forced at **every** mixed addition on the only nonsingular path. Delaying the choice of a spare leaf, even by an arbitrary finite number of levels, cannot replace the error correction on the used path.
