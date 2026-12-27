# When one occurrence can copy itself

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Central powers and existence](2026-12-26-central.md#the-result) · [One form throughout the history](2026-12-26-history.md#the-history-theorem)

## A criterion for a prescribed list

Assume $U$ is nonsingular and $T=U^s$ commutes with every mixed operator in the paired gate. Work in the rational space $V$. For a list $B=(b_i)$ let $E(B)$ be the smallest subset of $V$ containing zero, closed under $U^{\pm1}$, with the following rule.

* Include $D(y\pm z)$ whenever each operand is either already in $E(B)$ or is a raw label $U^a b_i$, $a\in\mathbb Z$. **If both are raw they must come from two distinct positions** of $B$. Generated labels may be reused arbitrarily.

Thus a single $x$ permits $Dx$ and $D(x+Dx)$. It need not supply $D(2x)$ directly. This is a closure by finite expressions. Every use of a raw position is local to the one operation, so two subtrees are free to use the same position at different times.

**Theorem 1.** On the descendants of a fixed nonzero $B$ there is a law with positive mass on a pure path at the root if and only if some entry of $B$ lies outside $E(B)$. If every entry lies inside, the possible starting probability vectors are exactly the normalized readings of the [conserved positive forms](2026-12-26-central.md#the-result) on the rational invariant span of $B$. This includes the case where neither set has a member.

If a global law exists, the assertion about pure mass also holds for global laws at $B$, and every such normalized quadratic reading at $B$ extends to a global law.

**Proof.** The set $E$ is unchanged by an operation. The new mixed positions are already generated, and the surviving raw positions correspond bijectively to the old ones up to powers of $U$. This proves both inclusions by induction on expressions. Appending or deleting a zero does not change $E$. The multiset of $U^\mathbb Z$-orbits of entries outside $E$ is also unchanged. When nonempty, give these occurrences positive weights depending only on their orbits and normalize. This is an entirely pure rule. On lists where the multiset is empty one may retain any existing global rule.

For the converse use the [history theorem](2026-12-26-history.md#the-history-theorem) to subtract the common quadratic contribution of the paths making infinitely many mixed choices. The remaining probabilities are nonnegative and obey the same conservation and spectator identities, with a constant residual total. In an ordinary split the full residual goes to the pure output. Indeed a path with a last mixed choice has zero mass by moving that choice forward by multiples of $s$ in the split tree. The same conclusion holds when the single nonzero input is in the second position, by comparing the pure outcome in the following argument.

In **any joint operation** every new mixed occurrence has residual zero. To see this for $z=D(x\pm y)$, repeatedly operate on the surviving pure pair. At times $0,s,\ldots,ks$ the corresponding mixed labels are $z,Tz,\ldots,T^kz$. Advance each independently by ordinary splits to $T^kz$. The first occurrence has retained its entire residual mass on its pure path, by the ordinary split property and spectator conservation. Its $k+1$ identical copies now have equal residual masses. Let $k$ grow. This proves the assertion, and a gate against zero in either order therefore carries the full residual to its one pure output.

Keep one designated surviving pure position for each original entry. They have labels $U^{j_i}b_i$, initially $j_i=0$. We can manufacture any prescribed finite collection of generated labels up to a common factor $T^N$, keeping the designated positions and keeping **all other residuals zero**. Here is the construction.

For each requested expression, work from its lower nodes upwards, reusing only the designated positions and fresh zeros. For a generated operand prepare an extra copy as a guard if the other operand is raw. By induction previously made labels can be kept as spectators while more are made. Different copies can come with different powers of $T$. At a node increase the power to a common $N$ so that the two operands can be supplied as $T^N y,T^N z$. On a generated occurrence apply the missing pure steps. On a raw occurrence $U^a b_i$ the number to apply is $sN+a-j_i$, made nonnegative by increasing $N$. Here is exactly where distinctness of the two raw positions is needed. A terminal power $U^a$ on the new output, even if negative, is paid for by a further increase of its power of $T$. All previously prepared values can likewise be advanced to any sufficiently late power. Centrality ensures every node carries the correct common factor.

When one input was generated and one raw, the pure output from the generated input might at first seem able to take some of the raw mass. Advance the guard once separately. The two resulting labels agree and the guard still has residual zero, so that output has residual zero too. For two generated inputs the operated total was already zero. For two raw inputs the two surviving pure outputs are precisely the new designated positions, and the new mixed outputs have residual zero in all cases. This proves the construction by finite induction, allowing as many repetitions as required.

If every $b_i$ is generated, prepare all of them and advance each designated position to the same late power of $T$ as its copy. Every occurrence now has zero residual, so the original residual total was zero. This proves necessity.

Conversely the invariant rational span is unchanged by each operation. The surviving pure labels give back the original inputs in the span since $U^{-1}$ is a polynomial in $U$. Thus a normalized form on that span defines a law throughout the descendant experiment by (1) and polarization. For a global extension use it on lists with that same invariant span and positive total reading. These properties are unchanged in both directions at each gate. Use the previous law elsewhere. $\square$

## Global uniqueness with quadratic readings available

**Theorem 2.** Suppose every nonzero rational invariant space admits a nonzero conserved positive semidefinite form. This is a finite test by the [successive kernel argument](2026-12-26-invisible-labels.md#deciding-whether-a-list-law-exists), applied to the present family. There is then a unique law on all lists exactly when

1. the cone of these forms is a ray on every nonzero rational invariant space, and
2. $x\in E((x))$ for **every** nonzero lattice label $x$.

The first test has the [semisimple decision procedure](2026-12-26-paired-decision.md#removing-one-layer-at-a-time). The second is an exact condition on individual expressions, with no general termination assertion. If either condition fails then two labels suffice to witness a difference between global laws.

**Proof.** Successively taking rational kernels gives a law on all lists. The first condition is necessary by the extension of readings, using two labels in the invariant space where two nonproportional forms have different ratios. One can read a form defined on a larger invariant space by restricting it on the span of the two labels.

If the second condition fails for $x$, take a nonzero conserved form $H$ on its invariant rational span $M$. Then $H(x)>0$ since a zero propagates to every word. Suppose first $H(DU^a x)>0$ for some $a\ge0$ and mixed letter $D$. Put $y=DU^a x$. Then $E((x,y))=E((x))$ since the extra entry is already generated. The rule outside $E$ gives zero to $y$, whereas the quadratic reading gives positive mass.

Otherwise the invariant span $N$ of all mixed words on $x$ lies in $\ker H$. Indeed all possible first mixed images $D U^a x$ lie there. On $M/N$ every mixed operator is zero and $U$ is invertible. One can weight the nonzero projected occurrences arbitrarily by their $U^\mathbb Z$-orbits. Use these weights on lists in $M$ with nonzero projection and any existing rule elsewhere. Membership is unchanged in both directions by invertibility of $U$ on the invariant spaces and quotients. The projections of $x$ and $2x$ are on different orbits, since $H$ descends there and is conserved under $U$. Again we have two rules.

If both conditions hold, every entry of every list is generated even from its own position. Theorem 1 gives the necessity of a normalized quadratic reading, and the ray fixes it. $\square$

## A useful automatic condition

If $T$ has a passing infinite place on a simple quotient with $|\tau t|=1$ and $t$ is **not** a root of unity, this quotient admits two different global rules. This includes the boundary case of joint spectral radius one.

Indeed $t^{-1}$ is conjugate to the algebraic integer $t$ and hence integral. Choose a large positive integer $m$ divisible by the rational primes below all prime ideals dividing $t-t^{-1}$. Then
$$
                       c=\frac{m+t}{m+t^{-1}}
$$
has modulus one at $\tau$ and is a nonunit. The two integral terms are coprime by the choice of $m$, and their absolute norms grow without bound. For nonzero rational quotient label $x$ the two labels $x,cx$ are on distinct $U^\mathbb Z$-orbits since $U^j x=cx$ would imply $t^j=c^s$.

Neither is generated from the pair, even allowing unrestricted repetitions. If one were, expand its expression as a binary tree with end rotations and divide out its scalar $1$ or $c$. This writes $x$ as a convex combination of vectors $A_i x$ where each nonzero $A_i$ is a product of doubled mixed letters with rotations and a scalar of modulus one at $\tau$. The coefficients are $2^{-d_i}$ for leaves of mixed depth $d_i\ge1$, with zero leaves kept. The norm in the [infinite-place proof](2026-12-26-central.md#why-a-removal-works) makes all these operators contractions in the weak sense. They are complex linear. If their convex combination fixes $x$, its every positive power does too. A supporting real functional at $x$ therefore takes its maximum on each word of that length applied to $x$, in particular on every $A_i^k x$. This is impossible since every such $A_i$ has spectral radius strictly less than one by the same algebraic integer argument, after stripping the scalars and powers of $t$. Distinct positive orbit weights outside $E$ distinguish the two laws.

On a successful chain of removals this distinction lifts to the original rational space and then to the lattice, by reading on that quotient and clearing a common denominator. For the remaining periodic case see the [two-label proof at equality](2026-12-26-ties.md#a-tie-cannot-use-itself).
