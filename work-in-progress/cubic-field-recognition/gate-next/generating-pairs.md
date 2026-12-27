# A probability deficit with a second family generating the whole ideal

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Gate and modular preparations](modular-deficits.md) · [Checks](check_generating_pairs.py)

## A simultaneous pair with no restriction to finitely many primes

Use the scalar single-total experiment of [the residue theorem](modular-deficits.md#prescribing-residues-at-a-history-with-a-defect), now including interchange of disjoint operations. Write $I$ for the unchanged ideal of the labels, $f=p-q$ for the deviation from Born and $\mathfrak d=(1+\theta)$. We call $f(x)<0$ a deficit, and call a history with any nonzero deviation a history with a defect.

**Theorem.** From any history with a defect and for every positive integer $m$, a continuation has a deficit $x$ and $m$ other nonzero occurrences $w_1,\ldots,w_m$ such that
$$
               x\mathcal O+w_i\mathcal O=I
                    \qquad(1\le i\le m).
$$
All the $w_i$ can be signed unit powers times one label. Their readings are unrestricted. The result allows $x$ to have arbitrarily many new prime divisors. No prime can divide both members of a displayed pair beyond the multiplicity in $I$.

One may in addition have any prescribed list of other nonzero occurrences with assigned residues modulo $\mathfrak m I$ for a fixed nonzero proper ideal $\mathfrak m$ coprime to $\mathfrak d$. One may prescribe the residue of $x$ there too, provided it generates $I/\mathfrak m I$ as an $\mathcal O$-module.

### Using few original inputs

Count the original wires at the start of a continuation on which it operates, counting each only once even if many descendants are used. For a set $P$ of $s$ primes, a continuation with a defect containing a label primitive throughout $P$ can be obtained using at most $5s$ original wires. If $\mathfrak d\notin P$ the same bound gives a deficit primitive throughout $P$. Here primitive at $\mathfrak p$ means nonzero in $I/\mathfrak p I$.

For $s=0$ no operation is needed. For $s=1$ a primitive wire is already present. The [upgrade to a deficit](modular-deficits.md#from-presence-to-a-deficit) away from $\mathfrak d$ costs at most two original wires from any given history containing a primitive wire and a defect. Indeed, split a single chosen primitive wire and then its primitive descendants, until either a primitive deficit appears or a pair consisting of one such primitive wire and one other occurrence has negative total deviation. The latter possibility uses the [pair lemma](modular-deficits.md#following-a-pair-through-every-trial) only on that pair. If neither happens then each primitive descendant has positive deviation at least the largest absolute deficit, impossible by normalization once the number of descendants exceeds the number of other wires.

For $s\ge2$, use the [induction and the family of residues $U$](modular-deficits.md#forcing-a-primitive-occurrence-from-separate-families) from the residue theorem, choosing $\mathfrak e=\mathfrak d$ if present. A deficit $x$ primitive at $P'=P\setminus\{\mathfrak e\}$ costs at most $5(s-1)$ original wires by induction. Call a wire outside if it is nonzero in $I/\mathfrak e I$. The task of reaching any history with a defect and a primitive occurrence throughout $P$ costs at most **three** more original wires. We give the argument, since eliminating all unclassified wires successively could spend too many.

Suppose no such history is possible within the additional budget. Choose an outside wire $w_0$. Prepare the family $C$ of residues $U$ from $x$ alone, with a deficit at one of its members. These use at most two additional origins, $x,w_0$, counting an origin already used as free. All members of $C$ vanish in $I/\mathfrak e I$ under the supposition. The defining comparisons of $U$ with $w_0$ give $f(w_0)>0$. Split $w_0$ in the first slot. Denote this new history by $H$ and the three outside children by $w_1,w_2,w_3$, with $w_1=aw_0$.

### One disjoint split tests all the other wires

At $H$ set $t=f(w_1)$. Every member of $C$ has deviation $-t$, by a gate with $w_1$ that produces a label primitive throughout $P$. Every outside wire $w$ has deviation $t$, since some member of $C$ makes such a label with $w$. Such a comparison costs at most one additional original wire. In particular $3t=f(w_0)>0$ by the split of $w_0$.

Let $h$ split $w_3$ in the first slot. At $Hh$ the same comparisons apply, with $t_h=f_{Hh}(w_1)$. As every output of $h$ is outside, $3t_h=t$. It follows that every survivor in $C$ or outside has its deviation divided by three by $h$.

Take any other nonzero wire $z$ and let $g$ operate on $z,w_2$. All outputs of $g$ are outside since $z$ vanishes modulo $\mathfrak e I$. Use $t_g,t_{gh}$ for the deviations at $w_1$ on these histories. The comparisons with $C$ apply to the outputs of $g$ and to $w_3$ or its sons at both histories where they occur. For this calculation the only further origin ever needed is $z$. Interchange identifies $Hgh$ with $Hhg$, so
$$
        f_H(z)=3t_g-t,\qquad f_{Hh}(z)=3t_{gh}-t_h,
        \qquad 3t_{gh}=t_g.
$$
Consequently $f_{Hh}(z)=f_H(z)/3$. The calculation is separate for each $z$, with the same $h$. Every spectator thus has its deviation divided by three while the operated deviation stays $t$. Normalization gives $0=t-t/3$, contradicting $t>0$.

This proves the bound for presence, and two more original wires suffice for the upgrade when required. In counting origins, any wire used in a later comparison is either an untouched original wire or a descendant of original wires that were counted already.

## Choosing the second family before the primes

First obtain a deficit $w$ primitive at $\mathfrak d$. For this **single** prime the preceding upgrade works directly. In the absence of a primitive deficit, operate on any primitive and any negative wire. The negative wire vanishes modulo $\mathfrak d I$, so all three outputs are primitive. This forces the pair's deviation to be nonnegative, and splitting one primitive wire repeatedly contradicts normalization as above.

Let $P$ be the set of prime divisors of $w\mathcal O I^{-1}$ and include also those of $\mathfrak m$ if using the optional residue prescription. This finite set excludes $\mathfrak d$. Now repeatedly split the deficit $w$ or a chosen negative child, which exists by the operated total. Every resulting label is a signed power of $\theta$ times $w$. Stop when there are at least $m+5|P|+1$ of them.

Apply the bound just proved at this new history, obtaining a deficit primitive throughout $P$. At least $m+1$ of the prepared wires have never been used. Take $m$ distinct from the deficit. The ideal identity in the theorem holds because every prime dividing $w\mathcal O I^{-1}$ was included in $P$. For the optional prescription use the pair lemma once more on the deficit with a fresh zero, with modulus the intersection of $\mathfrak m$ and $\prod_{\mathfrak p\in P}\mathfrak p$. Lift the prescribed generating residue to a generating residue for this modulus by the Chinese remainder theorem. The new deficit is still primitive throughout $P$ and none of the $m$ other wires was used. $\square$

The ideal conclusion makes the two wires jointly sufficient for producing arbitrary integral linear combinations up to unit scaling by ordinary circuits. It does not assert conservation of the deviation on that pair during an arbitrary circuit, or even that its initial total deviation is negative.

## A generating pair whose operated total differs from Born

**Corollary.** From any history with a defect one can reach a pair of nonzero wires generating $I$ whose total deviation is nonzero. In fact, start with the deficit $x$ and just one other wire $w$ from the theorem as constructed above, so that $w$ is primitive at $\mathfrak d$. One can leave this particular wire $w$ untouched and use it as a member of the pair.

Suppose instead that at every continuation leaving $w$ unused one has
$$
                  f(y)=-t,\qquad t=f(w),
              \quad\text{for every other wire } y
              \text{ with } y\mathcal O+w\mathcal O=I.             \tag{1}
$$
Call such wires partners. Put $\mathfrak n=w\mathcal O I^{-1}$. If $\mathfrak n$ is proper, apply the pair lemma at $(x,0)$ with modulus $\mathfrak n$ to prepare two partners in each unit residue of $I/\mathfrak n I$ and a further partner $y_0$ with a deficit. This is possible since $\mathfrak n$ is coprime to $\mathfrak d$. If $\mathfrak n=\mathcal O$, every other nonzero wire is a partner and one can simply use $y_0=x$.

At this history we have $t>0$. Split $y_0$ by $h$. All children are partners, so $t_h=t/3$. Every partner spectator and $w$ itself therefore has its deviation divided by three.

Take any other nonzero spectator $z$. For every prime dividing $\mathfrak n$, choose a nonzero residue $u$ such that all three outputs of $G(z,u)$ are nonzero in the residue field. This excludes at most four values including zero, since the coefficients on $u$ are units. Lift the choices to a unit residue modulo $\mathfrak n$. Operate by $g$ on $z$ and a prepared partner of this residue, distinct from $y_0$. All outputs are partners. In both orders of $g,h$, equation (1) and the operated totals give
$$
              f(z)-t=-3t_g,\qquad
              f_h(z)-t_h=-3t_{gh},\qquad 3t_{gh}=t_g.
$$
Thus $f_h(z)=f(z)/3$ for every such spectator. This would divide the deviation of the entire complement by three while preserving the nonzero deviation on $y_0$, contradicting normalization. $\square$

Only the sign-free conclusion is used here. A partner with positive total deviation need not give a deficit under further pair trials.
