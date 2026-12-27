# Recovering the field after removing the invisible labels

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Field and probability handoff](HANDOFF-2026-12-26.md) · [The cubic and quartic alternatives](2026-12-26-unit-return.md#cubic-or-quartic)

## An extremal minimum suffices

Let $\Lambda=\mathbb Z^n$ and $V=\Lambda\otimes\mathbb Q$. Use integer endomorphisms in a nonempty list $\mathcal P$ with designated member $U$. The gate takes any pair $x,y$ to
\[
         \big((D(x+y),D(x-y))_{D\in\mathcal P},\,Ux,Uy\big).
\]
Use $\mathcal D$ for two copies of $\mathcal P$ and one extra $U$. Write $\mathcal H$ for the cone of real symmetric positive semidefinite forms satisfying
\[
                H(x,y)=\sum_{D\in\mathcal D} H(Dx,Dy).            \tag{1}
\]
It is also the cone of nonnegative label readings conserved in sum, by the [parallelogram argument](../sections/recover.tex#L140-L155).

Take a nonconstant rational-valued score $f$ on $\Lambda$. Assume conservation of the centered readings $f(a+x)+f(a-x)-2f(a)$ for all integer references and input pairs. Use either [ambient minimum hypothesis](2026-12-26-unit-return.md#cubic-or-quartic). Denote the Hessian at the corresponding minimum by $H$, using the leading part for the large-scale test. The [degree proof](2026-12-26-unit-return.md#a-degree-bound-with-no-arithmetic-test-on-the-return) gives degree three or four, $0\ne H\in\mathcal H$, and for the leading symmetric tensor $T$ of degree $d$,
\[
      T(W^{d-1},V_{\mathbb R})=0,\qquad W=\ker H .
                                                                    \tag{2}
\]
Contractions of $T$ to any two slots satisfy (1). None of this uses rational irreducibility.

**Theorem 1.** Suppose $H$ spans an extreme ray of $\mathcal H$. Put
\[
          I=V\cap W,\qquad \bar V=V/I,\qquad
          \bar\Lambda=\Lambda/(\Lambda\cap I).
\]
Then $I$ is invariant and the following assertions hold.

1. In degree three $I$ is exactly the rational radical of the leading cubic tensor. The quotient has dimension three. The substitutions there commute and generate a mixed cubic field acting on itself. The leading score is a rational multiple of its norm. The quotient lattice is full and $H$ is a positive multiple of squared modulus at the complex embedding. Its rank is two. For an ordinary local minimum the entire score factors through this quotient and is a translated multiple of the norm plus a constant.
2. In degree four the induced return on $\bar\Lambda$ is unimodular.

Thus one nonunit determinant **on the observed quotient** forces a single cubic. To compute $I$ use rational linear equations when the Hessian is algebraic. Even for an unspecified real extremal Hessian at an ordinary or leading minimum, the cubic case identifies $I$ directly from the rational cubic. If $H$ is positive on each nonzero lattice label, the determinant test is simply $|\det U|\ne1$ and the field describes the original lattice. If the degree is known to be odd, no test on the return is needed.

**Proof.** By (1) every $D$ preserves $W$ and thus $I$. A symmetric form $B$ satisfying (1) with $W$ in its kernel is a multiple of $H$. Indeed $H\pm tB$ are positive semidefinite for small $t>0$ by positive definiteness on the real quotient, so extremality applies.

By (2), every contraction of $T$ with $d-2$ vectors in $W$ has this property. At least one of them is nonzero.
To see this, suppose that all vanish. If $\operatorname{rank} H\ge2$, descend from the vanishing with $s$ arguments in $W$ to that with $s-1$, starting at $s=d-2$. Fix $s-1$ such arguments and all but three of the remaining ones. The resulting symmetric tensor in three slots has the form $\ell(x)H(y,z)$ by the preceding observation. Symmetry forces $\ell=0$, since otherwise $H$ has rank at most one. This would give $T=0$. If $H$ has rank one, write $H=L^2$ in quadratic notation. Vanishing with $d-2$ arguments in $W$ says the top polynomial is divisible by $L^3$. Since $d\le4$ and the polynomial is rational, this unique factor of multiplicity at least three is rational up to scaling. Then a multiple of $H$ is a nonzero rational positive semidefinite invariant form, impossible by [integer contraction](2026-12-26-unit-return.md#the-fourth-derivative-and-the-flat-of-minima).

It follows that the rational radical $R$ of $T$ lies in $I$, since some contraction is a nonzero multiple of $H$. In degree three we have
\[
                         T(w,-,-)=a(w)H\qquad(w\in W)
\]
for a nonzero linear functional $a$ on $W$. For every $w\in I$ this is a rational matrix, hence zero by the same integer contraction. Therefore $I=R$ and $W/R_{\mathbb R}$ is a line. The leading cubic descends to $\bar V$, satisfies centered conservation there and its contractions span the induced $H$ over the reals. Apply the [one-invisible-direction theorem, score case](../sections/recover.tex#L48-L80) on $\bar\Lambda$. That case requires no image-span hypothesis. This gives the field, the rank and the form of the leading score.

At an ordinary minimum the quadratic term also annihilates $I$, by subtracting the Hessian of the cubic part from $H$. Stationarity then makes the linear term vanish on $I$. The descended score is a translated multiple of the norm modulo an affine function, by the same theorem. To remove the remaining linear function, in translated real coordinates write the norm term as $b s|z|^2$ with $s$ real and $z$ complex. A positive semidefinite Hessian has zero $ss$ entry so has zero $sz$ entries. Thus $z=0$ there and stationarity kills the linear term.

In degree four [the paired identity](2026-12-26-unit-return.md#the-fourth-derivative-and-the-flat-of-minima) gives $T(Ux_1,\ldots,Ux_4)=T(x_1,\ldots,x_4)$. Thus $U^{-1}R\subseteq R$ as preimage. Dimension gives equality and invertibility on $V/R$. There the injection $v\mapsto T(v,-,-,-)$ intertwines the inverse with a tensor cube of the transpose. All inverse eigenvalues are algebraic integers, hence the induced integer map is unimodular. Since $I\supseteq R$ is invariant, the same is true on $V/I$, proving the theorem. $\square$

## What uniqueness on lists implies

Use [the list axioms](../sections/onegate.tex#L34-L56) on every finite list containing at least one nonzero lattice label. In particular a gate with zero as second input must preserve total probability. Outputs identically zero on a nonzero pair are inconsistent with this rule, as is also seen by putting two identical copies of the pair on one list.

**Corollary 2.** If there is exactly one such rule, then $\mathcal H$ in Theorem 1 is a single ray. If also each nonzero label has positive probability on every pair containing it, then $I=0$. Thus with a nonunit return determinant the original system is precisely a mixed cubic field on a full lattice, and the rule is Born.

**Proof.** For any nonzero $J\in\mathcal H$ use the normalized $J$-values whenever their sum is nonzero and the given rule otherwise. This is again a rule since the sum is unchanged. Uniqueness makes the normalized rules for $J$ and $H$ agree on any pair with one common positive reference label. Such a reference exists by avoiding two proper subspaces. Varying the second label proves proportionality. A nonzero label of $I$ receives zero on a pair with the reference. Thus pair positivity gives the assertion. The [one-gate probability theorem](../sections/onegate.tex#L34-L56) applies to the recovered field. $\square$

The next result uses neither the score nor any minimum. It concerns existence on **all** lists. It makes no assumption on whether the endomorphisms commute.

## Deciding whether a list law exists

**Theorem 3.** For the integer pair gate above, a probability rule exists exactly when there is a descending flag of rational invariant subspaces
\[
                  V=V_0\supset V_1\supset\cdots\supset V_l=0
\]
and, on each $V_j$ with $j<l$, a nonzero real positive semidefinite form $H_j$ satisfying (1) for the restrictions, with $V_{j+1}=V_j\cap\ker H_j$. This is decidable. At a step with positive remaining dimension, any nonzero algebraic solution of the semidefinite problem can be used.

**Proof.** A flag gives a rule by using the first layer with some positive value, normalizing the values of that layer. All labels of the list lie in its domain by construction. Invariance keeps earlier layers zero, and (1) preserves the positive total, so this works.

Conversely fix an integral basis on the current invariant lattice. For each $N\ge1$ take the box $B_N$ of basis coordinates at most $N$ in absolute value. Prepare a single list with three copies of every label in
\[
                     B_N\ \cup\ \bigcup_{D\in\mathcal P}D B_{2N}.
\]
Write $w(x)$ for the probability of one occurrence. By permutation symmetry the copies have equal probabilities, and $w(0)=0$ by zero padding. Operating on any pair in $B_N$ leaves an outside copy of every label, including every output. Its probability is unchanged, so after the operation the new entries have exactly the $w$-values already on the original list. Thus one function on this finite set satisfies every pair equation with inputs in $B_N$.

Put $g(x)=\sum_{D\in\mathcal P} w(Dx)$ on $B_{2N}$. For $x,y\in B_N$ we have
\[
 \begin{aligned}
      2g(x)\le w(x)&=2g(x)+w(Ux)\le3g(x),\\
      g(x+y)+g(x-y)&=2g(x)+2g(y).
 \end{aligned}
\]
Consequently $w(x\pm y)\le3(w(x)+w(y))$ when the result belongs to $B_N$. From $x=0$ we can bound negative basis labels as well. Building any fixed $x$ by additions inside its own box gives $w(x)\le C_x\sum_i w(e_i)$ for a constant independent of $N$ whenever $x\in B_N$. Every other label in the prepared list is an output on some pair in the box, hence also vanishes if all basis weights vanish. Since the list is normalized this is impossible.

Divide by the sum of basis weights. A diagonal subsequence gives a nonnegative, nonzero $w$ on the whole lattice satisfying every gate equation, with no context left. The parallelogram identity holds for $g$ everywhere. Since $w(Ux)\le w(x)/2$, iteration gives $w(x)=2\sum_{i\ge0}g(U^i x)$. Thus $w$ also satisfies the parallelogram identity, so polarization gives a form as required.

The list rule restricts to every rational invariant subspace, on the saturated lattice in that space. Apply the argument again to the rational labels in the kernel of the selected form. This proves necessity and freedom of choice. Real algebraic elimination with trace one in the current basis finds an algebraic form or proves infeasibility. For an algebraic choice, expansion in a number field basis finds the rational kernel, an invariant subspace by positivity. Dimension falls at every step. $\square$

This extraction does not identify the probabilities assigned on an arbitrary small input list by the original rule. It constructs a conserved form from the existence of that rule. In particular, existence alone never requires an assumption of context independence.

## A unique law with arbitrarily many invisible layers

The pair positivity hypothesis of Corollary 2 is essential if we want to recover **all** the integer labels. Take the [eight-output gate](../sections/onegate.tex#L15-L33) over $\mathcal O=\mathbb Z[\sqrt[3]2]$ with return $u=13+10\sqrt[3]2+8\sqrt[3]4$ of norm five. For $h\ge2$ use the lattice
\[
              \Lambda=\mathcal O[t]/(t^h),\qquad
              D_d x=d(1+t)x
\]
for each member $d$ of its scalar list. Use the same distinguished member for $U$. Let $x_j$ denote the coefficient of $t^j$. Take score $N(x_0)$. Conservation follows from the original gate on constant terms. Both minimum tests hold by taking the real coordinate positive and the marked coordinate zero, and rounding large multiples for the large-scale test. The return determinant has absolute value $5^h$.

On any nonzero finite list find the smallest $j$ for which some label has $x_j\ne0$. The probabilities are uniquely given by the normalized values of $|\tau x_j|^2$ across that list. Here $\tau$ denotes the complex place. Indeed the substitution by $u(1+t)$ alone generates $K[t]/(t^h)$ over $\mathbb Q$, $K=\mathbb Q(\sqrt[3]2)$. Its minimal polynomial is the $h$-th power of that of $u$, by the nonzero derivative at each conjugate. The residue field has just the one balanced complex place by the original gate identity and expansion at the real place. The [classification of commuting gates](2026-12-26-commuting.md#uniqueness-and-the-recovered-algebra) therefore gives exactly this rule.

A list containing $1$ and $t^{h-1}$ assigns zero to the latter. A list with just $t^{h-1}$ assigns it probability one. Thus the rule is unique on **all** lists, the determinant test passes, and the gate still preserves many proper rational spaces. These systems show why the observed quotient and the original module must be distinguished.
