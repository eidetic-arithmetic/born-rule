# Copying with a hyperbolic lattice automorphism

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Arbitrary return, mixed-path theorem](2026-12-26-external.md#the-part-of-the-law-forced-by-infinitely-many-mixed-outputs) · [Earlier central-power criterion](2026-12-26-ties.md#classification-for-central-powers)

## An exact uniqueness decision without commutation

On a nonzero lattice $\Lambda$ consider the single gate
$$
        (x,y)\longmapsto
           \big((D(x+y),D(x-y))_{D\in\mathcal P},Ux,Uy\big)
$$
with the [list axioms](2026-12-26-all-paired.md#the-gate-and-the-criterion). The mixed letters $\mathcal P$ are an arbitrary finite nonempty indexed family of integer endomorphisms. Suppose $U$ is a **hyperbolic lattice automorphism**. In other words $\det U=\pm1$ and $U$ has no eigenvalue of absolute value one. No power of $U$ need commute with the mixed operators. Put
$$
           V=\mathbf Q\Lambda,\qquad A=\mathbf Z[U,\mathcal P]
                     \subset\operatorname{End}(\Lambda)
$$
with the identity included.

**Theorem.** There is exactly one law on all lists if and only if both tests below pass.

1. On every nonzero invariant rational subspace the cone of positive semidefinite real quadratic forms solving
   $$
                   H(x)=H(Ux)+2\sum_D H(Dx)                          \tag{1}
   $$
   is a single nonzero ray.
2. For every nonzero $x\in\Lambda$ there are an invertible mixed letter $D$ (invertible over $\mathbf Q$) and an integer $a\ge0$ such that
   $$
                          (U^a D)^{-1}x\in Ax .                      \tag{2}
   $$

Both tests are finite decisions. Test 2 alone is equivalent to copying from every singleton in the [side-branch criterion](2026-12-26-external.md#a-gate-test-using-just-one-starting-label). When it passes there is also a zero, one or multiple law decision. This includes every gate here with even one unimodular mixed letter. When it fails, if a law exists, two global laws differ already on two labels. The theorem leaves existence in that last case open.

The difficulty is chronological. Algebraically one can rotate any operand backwards by the pure return, since $U^{-1}\in A$. On the list a raw position can only move forwards. We use positive powers inside the operator algebra to write an integral lift of a long inverse as a **short sum of forward words**, each containing many mixed steps. Their two colors give disjoint occurrences on the actual list.

## The finite test and a missing orbit

Test 1 is a cone question covered by the [finite procedure for invariant subspaces](2026-12-26-paired-decision.md#executing-the-algorithm) applied to the indexed letters of (1). It uses no commutation assumption for the cones. For test 2 let $q$ be the least common multiple of the positive $|\det D|$ for invertible $D$, or one for an empty family. Choose $r>0$ with
$$
                             U^r-I\in qA .
$$
This is effective by Cayley–Hamilton and finiteness of $A/qA$. Use $r=1$ for $q=1$. Since $qD^{-1}\in A$, condition (2) is unchanged on replacing $a$ by $a+r$, even for negative $a$. Thus only $G=U^aD$ with $0\le a<r$ need be used.

As in the [local vector test](2026-12-26-hyperbolic.md#what-the-local-test-detects), look for a prime $p(G)\mid q$ for each $G$, with one common $x_p\in\mathbf Q_p\otimes V$ at each used prime such that
$$
                    G^{-1}x_p\notin A_p x_p,\qquad
                    A_p=\mathbf Z_p\otimes A ,
$$
for all $G$ assigned there. Existence of such data is precisely failure. Indeed $qG^{-1}x\in Ax$, so these are the only places needed by integral lattice membership. The reverse implication follows by openness of each failure, weak approximation and common scaling. Openness follows from compactness of $A_p$. The local tests are first-order over $\mathbf Q_p$, using a finite integral basis of $A$ obtained by closing under the generators. For an empty list of $G$ the empty assignment is a failure.

In a failure we can simultaneously avoid **all** rotations of the singular images. For each singular $D$ choose its own new prime where the characteristic polynomial of $U$ splits, using completely split primes of a splitting field. Use a primitive integral row annihilating $\operatorname{im}D$ and denote its nonzero reduction by $\ell$. In a Jordan chain choose the first vector $v$ on which $\ell$ is nonzero, using a chain where such a vector exists. All integer powers of $U$ give
$$
                        \ell(U^jv)=\lambda^j\ell(v)\ne0 .
$$
Indeed the previous chain vectors vanish under $\ell$, and the eigenvalue $\lambda$ is a unit. Add this open residue condition to the approximation. The resulting rational vector misses every $U^jD V$ for this $D$, as is seen by using a primitive integral row annihilating the rational image for $\ell$ and reducing before common scaling. Scaling preserves all the failures and rational subspace exclusions. Impose a nonzero real condition as well if necessary.

For an actual list $B=(b_i)$ use
$$
           L(B)=\sum_i A b_i,\qquad
           R(B)=\bigcup_{D,\,j\in\mathbf Z}U^jD L(B).
$$
Both sets are unchanged by a gate, using $U^{-1}\in A$ for recovery of the old inputs. Every mixed output belongs to $R(B)$, and membership in $R(B)$ is constant on a pure orbit. The multiset of orbits of entries outside $R(B)$ is therefore unchanged. For the failure vector just constructed we have $x\notin R((x))$. No copy of $U^s x$ can be made from the side branches, since all those branches have already taken a mixed step and can only stay in $R$ under pure steps or land there again under mixed steps.

If a law exists, on lists with an outside occurrence weight those occurrences by arbitrary positive numbers on their $U^\mathbf Z$-orbits and normalize, keeping the given law elsewhere. This respects every list axiom. In $(x,(1+q)x)$ both are outside. Indeed $L$ is unchanged from the singleton, and $q G^{-1}x\in Ax$ for every invertible choice, with rational subspace avoidance unchanged for singular ones. The two orbits differ, since an integer power of a lattice automorphism cannot have a rational eigenvalue $1+q>1$. This proves the nonuniqueness assertion.

## Forward digits in a matrix algebra

We need an elementary compression lemma. Fix a norm on $\mathcal A=\mathbf R\otimes A$. Take the unstable spectral projection $e$ of $U$ on $V_\mathbf R$ for eigenvalues of modulus greater than one. It is a real polynomial in $U$ by primary decomposition. Put
$$
                       J=\mathcal A e\mathcal A .
$$
On $\mathcal A/J$ powers of $U$ decay exponentially, since $U^s(1-e)$ does so in $\mathcal A$. Write bars for images in this quotient with a fixed quotient norm. If $J=\mathcal A$ take all barred norms zero.

**Lemma.** Each $a\in A$ with $\|\bar a\|\le1$ is a sum of $O(\log(2+\|a\|))$ signed words in the original letters, including the empty word. Only nonnegative powers are used.

First consider $z\in A$ with $\|(1-e)z\|$ bounded. Round $U^{-1}ez$ to a nearest lattice element $z'$ of $A$. Then
$$
           z=U z'+d,\qquad \|d\|=O(1),\qquad \|(1-e)z'\|=O(1).
$$
Iterate. After $j$ steps the expanding part is $U^{-j}ez$ plus the sum of the earlier bounded rounding errors projected by $e$ and acted on by successive inverse powers. These are summable because $U^{-1}$ contracts exponentially there. Thus in $O(\log(2+\|z\|))$ steps we reach a fixed ball, giving the desired expansion of $z$ since the finitely many digits are fixed integral combinations of forward words.

For general $a$, choose fixed forward words $B_i$ spanning $\mathcal A$ over $\mathbf R$. Thus $J=\sum_i B_i e\mathcal A$. A fixed linear splitting gives
$$
             a=a_0+\sum_i B_i v_i,\qquad
             \|a_0\|\ll1,\quad v_i\in e\mathcal A,\quad
             \|v_i\|\ll 1+\|a\|.
$$
Round the $v_i$ to elements $z_i$ of $A$. The remainder $a-\sum_i B_i z_i$ lies in a fixed ball of $A$. Each $z_i$ has bounded stable part, proving the lemma. Using a **two-sided** ideal permits arbitrary fixed letters after the expanding powers. These letters are needed when the expanding space itself fails to be invariant under the mixed operators.

## Enough disjoint paths at the beginning

Assume test 2. The additive group $I$ spanned by all forward words containing a mixed letter is an ideal of $A$. We have $x\in I x$ for every lattice vector. It follows that $1\in I$. Start with the identity matrix and treat one basis vector of $\Lambda$ at a time. If its current image is $z$, multiply on the left by $1-b$ with $b\in I$ and $bz=z$. Previous zeros persist. The final matrix is zero and is congruent to $1$ modulo $I$.

Consequently for every $h\ge1$ there is an identity
$$
                1=\sum_{i=1}^{O(h+1)} c_i W_i,\qquad
                  c_i\in\mathbf Z,\quad |c_i|\le\exp(O(h)),          \tag{3}
$$
where each word has length $O(h)$ and at least $h$ mixed letters. To see this, raise a fixed expression of $1$ in $I$ to the $h$th power. The resulting words have entries of size at most $\exp(O(h))$. Take a maximal linearly independent subset and use the lattice it spans. As a sublattice of the saturated integral lattice in that span its index is $\le\exp(O(h))$ by a nonzero maximal minor. Adjoin words until all are in the enlarged lattice, at most $O(h)$ steps since each divides the index by at least two. Reduce the coefficients of the adjoined words modulo the original index. Solve for the remaining integral coefficients on the independent subset by Cramer's rule. This proves (3).

The rightmost letters of each $W_i$ act first. In particular every path for $W_i$ leaves the pure branch within the first $O(h)$ steps. Distinct paths may use the same operators, since we will assign separate binary color strings to **occurrences** of the words.

## Lifting the inverse at the right time

Fix $0\ne x\in\Lambda$. Choose a large $h$ and $s=C_0 h$ with the integer $C_0$ to be chosen. Apply (2) repeatedly, starting at $U^s x$. Each inverse step lands in the cyclic lattice of its input, so the successive lattices are nested. There is a product $P=G_1\cdots G_h$ from the finite list with
$$
                   P^{-1}U^s x\in Ax .
$$
In particular $\|P^{-1}\|\le\exp(O(h))$. Put $d=|\det P|$, so $dP^{-1}\in A$.

We need an operator $a\in A$ with this value on $x$, of at most exponential norm and exponentially small modulo $J$. Start with **any** lift $a_1\in A$, and put
$$
       K_x=\{b\in A:bx=0\},\qquad
       b_1=U^{-s}d(a_1-P^{-1}U^s)\in K_x .
$$
Here it matters that $U^{-1}$ belongs to $A$. In the fixed lattice $K_x$ reduce $b_1$ modulo $dK_x$ to $b$ of norm $O_x(d)$. Then
$$
           a=P^{-1}U^s+U^s b/d
              =a_1+U^s(b-b_1)/d\in A,\qquad
           ax=P^{-1}U^s x .                                        \tag{4}
$$
The side on which $U^s$ acts has changed in the correction term. We have
$$
              \|a\|\le O_x(1)\exp(O(s+h)),\qquad
              \|\bar a\|\le O_x(1)\exp(O(h)-\kappa s)
$$
for some $\kappa>0$, by exponential decay in the quotient on both sides. All exponential rates here and in (3) are independent of $x,h,s$ and the inverse choices.

Choose $C_0$ large enough to exceed the length constant of the $W_i$ and make $\|c_i\bar a\|\le1$ for all sufficiently large $h$ (depending on $x$). Expand $a=\sum_i(c_i a)W_i$ by (3), and apply the lemma to each $c_i a$. The result is
$$
              P^{-1}U^s x=\sum_{\ell\le O_x(h^2)} \pm B_\ell W_{i_\ell}x         \tag{5}
$$
with every $B_\ell$ a forward word. The $h$ terminal mixed operations to be performed after this sum need not be the mixed letters occurring inside it.

## The actual experiment

Take $h$ so large that (5) uses at most $2^{h-1}$ terms. Split $x$ against zero, following its pure path through $U^s x$. Obtain every requested $B_\ell W_{i_\ell}x$ from the side branches. At each mixed step in a split, the same output occurs in two colors. Give every term its own string of $h$ colors for the first $h$ mixed steps. No requested path is a prefix of another, since a prefix would have the same first $h$ colors. Every path leaves the designated pure path by time $s$, by the choice of $C_0$. The union of these finite paths is realized by splits, retaining the designated occurrence as a spectator while completing all side branches.

Use a full binary tree of depth $h$ with successive levels from the root given by $G_1,\ldots,G_h$. At a node for $G=U^aD$, take the required mixed output and follow it by $a$ pure steps. Put at most one term into each bottom pair, on the right against zero on the left, taking the required sign. Add higher up. Thus the final label is $P$ applied to (5), exactly $U^s x$ by (4). The extra copy used only side branches and zeros.

This proves the side-branch criterion for every nonzero $x$. To recall the consequence, in the split experiment the pure mass after this segment is at most half the starting mass, by the equal copy paid for out of the side branches. Repeat at the new label. Every eventually pure path has zero mass. By the [mixed-path theorem](2026-12-26-external.md#the-part-of-the-law-forced-by-infinitely-many-mixed-outputs) the entire initial vector on any list is read by a form (1) on its invariant rational span. This span is unchanged under gates because $U^{-1}\in A$. Every such normalized reading works throughout that span class. Indeed a nonzero form there has positive total on any generating list since its kernel is invariant. Thus existence is exactly availability of a nonzero form on every nonzero invariant space, decidable by [successive rational kernels](2026-12-26-invisible-labels.md#deciding-whether-a-list-law-exists). Two nonproportional forms are distinguished by the ratio on two lattice labels, and their restrictions give two choices on the invariant span of those labels, retaining a given global law elsewhere. This proves the theorem.

The preceding construction uses hyperbolicity in the digit lemma and the exponential estimate in (4). Unimodularity enters independently, both for preserving $Ax$ and for reducing the kernel correction after pulling it back through exactly $s$ pure steps. A noninvertible reduction of $U$ at a finite prime can obstruct that pullback even though $U$ is nonsingular over $\mathbf Q$.
