# A finite decision for commuting gates with arbitrary return

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Handoff](HANDOFF-2026-12-26.md) · [Mixed-path theorem](2026-12-26-external.md#the-part-of-the-law-forced-by-infinitely-many-mixed-outputs) · [Conserved forms](2026-12-26-commuting.md#all-the-data-from-one-specified-start)

## Decision theorem

Use the [list axioms](2026-12-26-all-paired.md#the-gate-and-the-criterion) on a nonzero lattice $\Lambda$ of finite rank. Take a finite nonempty list $\mathcal P$ of integer endomorphisms and an arbitrary integer endomorphism $U$. Assume that **all** these maps commute. The gate acts on two occurrences by
$$
       (x,y)\longmapsto ((D(x+y),D(x-y))_{D\in\mathcal P},Ux,Uy).
$$
In particular $U$ need never occur among the mixed operators. Zeros, singular maps and repetitions are allowed.

Put $V=\mathbb Q\Lambda$ and $A=\mathbb Q[U,\mathcal P]\subseteq\operatorname{End}(V)$ with identity. In each local factor of this commutative Artin algebra write $K$ for its residue field and $u,d$ for the images of $U,D$. These are algebraic integers. Count conjugate complex embeddings as a single place. Use the following three tests **separately on each factor**.

* **Balance.** Some infinite place $\tau$ satisfies
  $$|\tau u|^2+2\sum_{D\in\mathcal P}|\tau d|^2=1.$$
* **Common prime.** Some prime ideal $\mathfrak p$ of $\mathcal O_K$ satisfies $u\notin\mathfrak p$ and $d\in\mathfrak p$ for every $D$.
* **Strict contraction.** Some infinite place $\tau$ has $|\tau u|=1$ and $2|\tau d|<1$ for every $D$.

**Theorem.** A probability law on all lists exists exactly when each factor passes at least one test. It is unique exactly when all the following hold.

1. As algebra and faithful module, $(A,V)\simeq(K[t]/(t^e),K[t]/(t^e))$ for one number field $K$ and $e\ge1$.
2. There is exactly one balanced place, and the strict contraction test fails.
3. For some individual $D_0$, the element $d_0$ is a unit in $\mathcal O_K[1/u]$. Equivalently $d_0\ne0$ and every prime dividing it divides $u$.

Balance entails $u\ne0$, since otherwise $1/2$ would be an algebraic integer in a normal closure. In the unique case the law reads the [first nonzero coefficient](2026-12-26-commuting.md#uniqueness-and-the-recovered-algebra) across the list, by squared modulus at the balanced place. In every case with multiple laws two entries suffice to see a difference.

These are finite tests by rational algebra, ideal factorization and real algebraic comparison. For the common prime test if all $d$ vanish there is such a prime exactly when $u\ne0$. Otherwise factor any one nonzero $d$. The distinction between a **common** prime for existence and a **single** $d_0$ surviving all primes away from $u$ for uniqueness is essential.

## Which paths can carry mass

For each starting list $B$, split its entries against zero. By [the mixed-path theorem](2026-12-26-external.md#stop-at-the-next-mixed-position), paths making infinitely many mixed choices contribute the readings on $B$ of one positive semidefinite form $H$ on the realification of $M=\sum_{b\in B}Ab$, with
$$
                   H=H\circ U+2\sum_D H\circ D.                 \tag{1}
$$
The remaining paths are eventually pure. A path having a last mixed step has mass zero here. At depth $n$ move that last mixed letter to any position after the preceding prefix of the path, across the subsequent copies of $U$. The resulting labels coincide by commutation and hence have equal probabilities in the full split tree. Their number tends to infinity. Thus the only possible extra mass at each occurrence is on the entirely pure path.

The [forms-to-places argument](2026-12-26-commuting.md#all-the-data-from-one-specified-start) applies to (1) unchanged. It uses commutation and the sum of squared norms identity on the positive definite quotient. The tuples are distinguished by $U$ and $\mathcal P$ together. The cone consists of independent positive semidefinite symmetric or Hermitian forms at balanced places on the tops $M_i/\mathfrak m_iM_i$ of the local components, where $\mathfrak m_i$ denotes the maximal ideal.

Here is a useful test even for a list where a single occurrence cannot copy itself. Fix $b\in B$. Suppose splitting the pure paths of **all** entries through $N$ steps lets one make a further $U^N b$ from the side branches and zeros alone. Let $p_j(c)$ be the pure cylinder mass at depth $j$ from occurrence $c$. Apply this same construction starting at pure depth $r$, ignoring all earlier side branches. Commutation multiplies all the labels by $U^r$. The pure target remains a spectator, so
$$
          p_{r+N}(b)\ \le\ \sum_{c\in B}(p_r(c)-p_{r+N}(c)).
$$
The right side tends to zero by monotonicity. Separate constructions for different targets suffice.

### Scheduling a finite expression

On a rational invariant space where $U$ is invertible one may work formally with $U^{\pm1}$. A finite expression for $b$ may use leaves
$$
                    U^a D c,\qquad c\in B,\quad a\in\mathbb Z,
$$
fresh zeros, unary applications of mixed operators or $U^{\pm1}$, and binary operations $D(x\pm y)$. Move the powers of $U$ down to the leaves. Assign the finitely many nonzero leaves distinct nonnegative split times $j$ on the corresponding pure paths. Choose $N$ larger than every $j$ and with $N+a\ge j$ for every assigned leaf. The side occurrence $DU^j c$ needs just $N+a-j$ more pure steps. Unary mixed operators use a zero partner. The resulting ordinary circuit makes $U^Nb$, leaving the pure occurrences untouched. It is legal to continue a side branch beyond time $N$. No inverse map is used in the experiment.

## Laws on the simple factors

A balanced place gives a normalized squared modulus on $K$. At a common prime give equal weight to the entries of minimum valuation, with $v(0)=+\infty$. Pure outputs preserve the valuations and every mixed output lies strictly above the old minimum. At a strictly contracting place use just the entries of largest modulus. Pure outputs preserve the moduli and every mixed output has modulus at most $\rho$ times the old maximum, with $\rho=2\max_D|\tau d|<1$. Each rule preserves spectators and the operated total, including when the operated entries are both zero.

A rational composition series of $V$ gives a rule on all lists from these rules. In a descending filtration use the first simple quotient with a nonzero projection of an entry, reading the whole list there. The quotient stays the same after the operation because a projected nonzero list remains nonzero. This proves sufficiency.

Conversely each residue field occurs as an invariant simple subspace. Indeed each local factor acts on a nonzero component by faithfulness, and its last nonzero radical layer contains a simple line. The lattice in that line contains an integer multiple of $\mathcal O_K$ in field coordinates. It suffices to force balance there when both other tests fail. If $u=0$ the pure paths die and (1) already does this. Henceforth take $u\ne0$ and some $d\ne0$.

## Reproducing a whole finite list

Suppose there is no common prime and no strictly contracting place. At a place with $|\tau u|=1$ some $d_\tau$ has $2|\tau d_\tau|>1$. Equality is impossible since $|\tau(2d)|^2=1$ would make $1/4$ an algebraic integer. At each other infinite place choose any nonzero $d_\tau$.

Let $S$ be the finite set of primes away from $u$ dividing at least one **nonzero** $d$. For each $p\in S$ choose $d_p$ a unit at $p$. If $S$ is empty use a single dummy index with any nonzero $d_p$. For each index set
$$
             \mathfrak a_p=\prod_{q\in S,\ q\ne p}q^m .
$$
Take $h$ so that $2^h$ is at least the number of indices plus the number of infinite places plus one. Fix $m$ at least $h$ times the largest valuation at $S$ of any nonzero $d$ (zero suffices for empty $S$). Choose one fixed index $*$.

Use the Minkowski supremum norm on $K$. For a large $R$ take as list the union of the nonzero elements in these ideals of norm at most $R$, scaled together into $\Lambda$. We suppress this common scaling. For any target $b\in\mathfrak a_p$ on the list, begin a binary sum tree with $h$ levels of $d_p(x+y)$. At its $2^h$ positions insert the following subtrees, padding unused positions with zero. A subtree of type $(d',a,I)$ uses $k$ more levels of $d'(x+y)$ over $2^k$ leaves $u^a d' x$, with $x\in I$. Each of its variables has coefficient
$$
                         P=d_p^h(d')^{k+1}u^a .
$$

* For each index $q$ use $(d_q,0,\mathfrak a_q)$.
* For each infinite place $\tau$ use $(d_\tau,a_\tau,\mathfrak a_*)$. Choose $k$ large and then integers $a_\tau$ so that $2^k|\tau P|>4$ for its assigned place, for every $p$. Where $|\tau u|=1$ use $a_\tau=0$ and the strict gain above. Else use a large exponent of the appropriate sign.
* Use one extra subtree $(d_*,-a,\mathfrak a_*)$ with $a$ large enough that $P\mathfrak a_*$ has valuation at most zero at every prime dividing $u$, simultaneously for all $p$.

The image of the product of all input ideals under the sum is the sum of the fractional ideals $PI$. It contains $\mathfrak a_p$. At $q\in S$ the subtree for $q$ gives valuation $h v_q(d_p)$, zero for $q=p$ and at most $m$ otherwise. Away from $S$ and $u$ the first group gives valuation zero, and the last group handles the primes of $u$.

Over $\mathbb R$ the map has a right inverse with every coordinate of norm at most $\|b\|/4$. For place $\tau$ put the $\tau$ component of $b$ divided by $2^k\tau P$ in each of its assigned $2^k$ variables at that component alone, and put zero everywhere else. The map is rational, so its kernel intersects the product lattice in a full lattice of the real kernel. Subtract an arbitrary integral preimage from the small real one and round the difference in this kernel lattice. Adding back gives an exact integral preimage with every coordinate of norm at most
$$
                          \|b\|/4+C.                            \tag{2}
$$
The covering constant depends only on the fixed tree and ideals. Take the maximum over the finitely many $p$ and then take $R$ large enough that $R/4+C\le R$ and the list is nonempty. Each input is now zero or a label on the list. The construction for $b$ may reuse any input arbitrarily often by [scheduling](#scheduling-a-finite-expression). All the pure masses vanish. Since the list has total one, (1) forces balance. This completes necessity for existence.

## Copying every single label

Assume $A$ local, $u\ne0$, no strict contraction and $d_0$ a unit after inverting $u$. We will produce **one finite identity of circuits on the whole module**. This time the target list may consist of just one entry. We use the order $T=\mathbb Z[U,\mathcal P]\subset A$ itself, including its nilpotents. This is a full lattice, since it spans $A$ and is contained in the integer matrices.

In $T[1/U]$ the letter $D_0$ is a unit. Indeed mod out by the nilpotent kernel of $T\to K$. The residual order is integral in the sense that $\mathcal O_K$ is finite over it. After localization every maximal ideal of the residual order lifts to one upstairs, so none contains $d_0$. A unit modulo a nilpotent ideal lifts to a unit. Consequently for every $j\ge1$ there exists $n\ge0$ with
$$
                          U^n D_0^{-j}\in T.                    \tag{3}
$$
Here $U,D_0$ are invertible in $A$ because their residues are nonzero.

Use a fixed tree as above with $h$ levels of $D_0$ at the top, one subtree per infinite place and one extra subtree. Variables now range over $T$. Take the extra coefficient to be $D_0^{h+k+1}U^{-n}$ with $n$ as in (3) for $j=h+k+1$. Its image **alone** contains $T$ because its inverse belongs to $T$.

On $A_{\mathbb R}$ use the maximum of fixed norms on the real local components indexed by the infinite places. On the component for $\tau$ a multiplication by an element has eigenvalues given by its residue at $\tau$ and possibly the complex conjugate. In the assigned subtree choose
$$
                        P=D_0^h D_\tau^{k+1}U^{a_\tau}
$$
with $\|(2^k P)^{-1}\|_{\mathrm{op}}<1/4$ on that component. For $|\tau u|=1$ this works at $a_\tau=0$ by taking $k$ large, since $(2D_\tau)^{-1}$ has spectral radius less than one. For the other places fix this common $k$ first and then take a power of $U$ in the expanding direction. Nilpotent parts cause no problem since powers of an operator of spectral radius less than one tend to zero. The same componentwise right inverse and kernel rounding give, for each $z\in T$, an exact expression
$$
               z=\sum_i P_i z_i,\qquad
               z_i\in T,\qquad \|z_i\|\le\|z\|/4+C,            \tag{4}
$$
where $i$ ranges over the individual leaves. The coefficients belong to $T[1/U]$. All inputs in (4) are integral in the original order.

Choose a fixed ball in $T$ of radius $R>4C+1$. Iterate (4) outside the ball, using it at least once even if the initial target is small. Each branch reaches the ball in finitely many steps since the norm at least halves outside it. The finite set of possible terminal inputs consists of integer polynomials in the original letters. Express each as a sum of signed words, including the empty word. Choose $L\ge1$ so that $2^{L-1}$ accommodates both sign counts separately for **every** terminal input.

A depth $L$ tree entirely of $D_0$, with subtraction at the root and addition below, produces $D_0^L$ times any terminal input on word leaves. Put the positive words in the left half and the negative words in the right half, filling vacancies by zero. The cost of this extra multiplier can now be paid **before recursion**. By (3) choose $N$ so that
$$
                           z=U^N D_0^{-L}\in T.
$$
Start (4) at this $z$. Attach the terminal trees just described. Since every terminal value acquires the same factor $D_0^L$, the resulting expression is exactly $U^N$, regardless of the different recursion depths.

To check the available leaves, (4) uses actual binary gates with a unary $D' U^a$ on each input of its subtrees. At least one such level occurs above every terminal tree. Commute that unary mixed letter down through all operations to its word leaves. Each nonzero word therefore contains a mixed letter and can begin with that letter on the original $x$. Move all powers of $U$ to the leaves as well. The [scheduling argument](#scheduling-a-finite-expression) now produces $U^{s+N}x$ from sides at times $j<s$, for some sufficiently large $s$, while preserving the pure occurrence through $s+N$. This proves the copying claim. By the [one-label test](2026-12-26-external.md#a-gate-test-using-just-one-starting-label), every starting probability vector is given by (1).

## Distinguishing two rules

Assume existence. Two distinct local factors give different rules by prioritizing one or the other component, on a pair with one nonzero entry in each. Any two rules on a simple subspace can also be distinguished in the original problem by choosing a composition series with that subspace last. The following tests all take place on such a line.

* At a common prime one may weight the minimum entries by any positive function constant on equivalence classes under multiplication by $u^{\mathbb Z}$. Choose $x$ and $nx$ with $n>1$ a rational prime away from the residue characteristic and the norm of $u$. The valuations agree but the classes differ by taking field norms. Thus the two entries can have different weights.
* At a strictly contracting place one may use **all** moduli above $\eta$ times the maximum, for any $\rho<\eta<1$. For large $n$, the list $(nx,(n+1)x)$ distinguishes this rule from maximum alone.
* If neither test holds, balance is necessary. Suppose every $d$ fails the individual unit condition. For each $D$ choose a prime away from $u$ containing $d$, using any such prime for zero. On lists with an entry minimizing the valuations at **all** the chosen primes, read uniformly just these simultaneous minima. Else keep the balanced rule. The vector of minima persists, and membership persists exactly on the pure outputs since each mixed output misses at least its own prime. Thus even the switch between rules is legal. Taking $(x,nx)$ with $n$ divisible by one chosen residue characteristic distinguishes the rules.

We are left with the local case of [single-label copying](#copying-every-single-label). The [uniqueness proof for conserved forms](2026-12-26-commuting.md#uniqueness-and-the-recovered-algebra) now applies. To spell out the dependencies, two rays on $V$ are distinguished by normalizing each wherever its total is positive and keeping an existing rule on lists of total zero. Different forms up to scale differ on a pair with a common positive reference, by density of rational points and clearing denominators. Thus uniqueness forces one balanced place and a one-dimensional top. A lift of its generator identifies $V$ with $A$ by nilpotence and faithfulness. One can replace the law on any submodule alone since $U$ is a unit of $A$, so membership of a whole list in that submodule is preserved in both directions. Applying the same ray test to the maximal ideal $\mathfrak m$ if nonzero forces $\dim_K\mathfrak m/\mathfrak m^2=1$. It is principal, giving $A=K[t]/(t^e)$ by the coefficient-field argument in the linked proof.

Conversely every nonzero submodule in this last case is $(t^j)$ with one-dimensional top. Single-label copying forces the one normalized reading on each list. If $j$ is the first index represented in it, this is
$$
                       \frac{|\tau x_j|^2}{\sum_{y\text{ on list}}|\tau y_j|^2}.
$$
This proves the theorem. $\square$
