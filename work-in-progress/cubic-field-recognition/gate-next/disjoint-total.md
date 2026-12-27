# One operated total with periodic dependence on disjoint gates

Jason Gray and Nick Etz · Eidetic Arithmetic research programme · research draft.

27 December 2026 · [Finite checks](check_disjoint_total.py) · [Handoff](HANDOFF-2026-12-26.md)

Use the [standard vector gate and circuit conventions](matched-generations.md#experiment-and-conclusions). Write $T_g p(j)$ for the reading after a gate $g$ on wires other than $j$. Use only gates with a nonzero input when counting gates. At every history require exact conservation of the **one** operated total. No comparison on two parallel gates is assumed.

## Disjoint differences with arbitrary nonzero multipliers

**Theorem.** Suppose there is a finite list of nonzero complex numbers $z_1,\ldots,z_r$ such that for every history, every $r$ disjoint available gates and each surviving occurrence $j$,
$$
                 \prod_{i=1}^r (T_{g_i}-z_i)\,p(j)=0.                 \tag{1}
$$
Then the readings throughout are Born. The conclusion also holds if (1) is imposed on the deviations from Born. The [multipliers may depend on which input slots are occupied](#counting-the-three-kinds-of-gate-independently). **For scalar labels $d=1$ even zero multipliers are allowed.** In particular this covers [finite commuting counters with transient states](#scalar-labels-and-finite-counters-with-transient-states).

For instance, on every disjoint family let the spectator reading at the corner $J$ be a sum
$$
                     \sum_{z\in Z} z^{|J|} P_z(\mathbf 1_J)
$$
for a fixed finite $Z\subset\mathbb C^\times$ and polynomials of uniformly bounded degree $s$. Their coefficients may be different on every cube, with no requirement to split the law itself into compatible components. Taking $s+1$ copies of every $z$ in (1) suffices. Indeed the factors commute, and applying the matching factors first to a summand takes $s+1$ ordinary differences of its polynomial, times a scalar. This covers dependence on an arbitrary fixed residue class of the number of operated blocks, including a parity bit together with bounded-degree terms. It extends the [ordinary difference theorem](single-cubes.md#the-complement-identity). In a counterexample every prescribed finite list of nonzero multipliers must fail on some cube.

### A signed law with a fixed multiplier on spectators

Consider complex signed readings $u$, of uniformly bounded sum of absolute values, on all continuations of one vector list. Keep the simultaneous equalities, commutation and zero conventions, exact single operated totals, and require that every gate multiply each spectator reading by a fixed $z\ne0$. No normalization is imposed.

At any history the following list exhausts the possibilities for the readings there.

* For $z=1$ they are a multiple of $|x|^2=\|\tau x\|^2$.
* For $z=-1$ and $d=2$ they are a multiple of
  $Y(x)=\operatorname{Im}(\overline{\tau x_1}\,\tau x_2)$.
* In all other cases they vanish.

Here the multiple is common to the present list. We need no assertion that it is common to different lists.

To prove this, start anew at the history in question. Multiply the readings after $n$ more gates by $z^{-n}$. Spectators are now protected, and a gate multiplies the operated total by $b_0=1/z$. Use the [duplicate column transfer](causal-histories.md#a-transfer-for-arbitrary-gates) with one change. For an output $s$ of the scalar duplicate tree $E$ at path depth $d_s$ in individual splits, weight its auxiliary reading by $b_0^{-d_s}$ in the sum defining the auxiliary law. Repeated single splits now recover the initial readings exactly. Comparing marked outputs on twin copies works unchanged since spectators are protected. This gives a function $w$ on all labels reachable from the present list, agreeing there with the initial readings and satisfying the operated equation with multiplier $b_0$. For $|z|=1$ the sum of absolute values on every reachable list is still uniformly bounded, by running all copy circuits together. We will only use this bound after restricting $z$.

Follow the [simultaneous lattice construction](2026-12-26-three-sharp.md#one-functional-equation-on-an-entire-lattice) on the generated lattice $M$, which spans $K^d$ over the rationals for any nonzero vector start. For sufficiently large $m$ put
$$
                    F(x)=b_0^{-2m}\sum_{h\in D^m} w(hx).
$$
Here $D$ is the column of two full second-slot levels, counting multiplicities. Refining by one column multiplies the sum by $b_0^2$, so $F$ is well defined and extends $w$. The three gate rows $(A_i,B_i)$ satisfy
$$
            \sum_i F(A_i x+B_i y)=b_0(F(x)+F(y))\qquad(x,y\in M).   \tag{2}
$$
The three differences killing the separate rows and a fourth killing the $y$ term give $\Delta_v^4 F(x)=0$ since $b_0\ne0$. As in the cited construction $F$ is polynomial of total degree at most three in rational coordinates and $F(0)=0$.

Complexify and take a nonzero component of fixed multidegree in the three embeddings. List the conjugates of $\theta$ in that component, with repetitions, as $t_1,\ldots,t_k$ and put $t=\prod_j t_j$. Write $a=\theta^3,b=-\theta^2,c=\theta^4$. Multiplication by these scalars on the argument multiplies the component by $A=t^3,B=(-1)^k t^2,C=t^4$, respectively. Equation (2) separates by multidegree. Suppressing the other components, putting successively $y=0$ and $x=0$ gives
$$
          (A+B+C)F(Sx)=b_0 F(x),\qquad
          (A+B+(-1)^k C)F(Ry)=b_0 F(y).                          \tag{3}
$$
Now set $Sx=Ry=v$. The outputs are $v,v,0$, so for odd degree $A+B=1$. This excludes degree three. Indeed $t$ would be a root of $t^3-t^2-1$, whereas its modulus for three factors is $\theta^a$ with $a\in\{-3/2,0,3/2,3\}$. In degree one (3) and finite order of $S,R$ require $|1+C|=|1-C|$, impossible because each conjugate of $\theta^4$ has nonzero real part. The two nonreal conjugates have the same real part $(\operatorname{Tr}(\theta^4)-\theta^4)/2\ne0$.

In degree two the same substitution gives $A+B+C=1$, so $t^2+t^3+t^4=1$. The polynomial factors as $(t+1)(t^3+t-1)$. Its cubic roots are the inverse conjugates of $\theta$ and no product of two conjugates has modulus one. The factors must be two distinct embeddings. A repeated real factor has the wrong modulus, and a repeated nonreal factor of modulus $\theta^{-1}$ after squaring cannot give the positive root. Equation (3) now gives $b_0^2=1$ by $R^2=1$. In particular the total variation bound is available.

Terms with a real and a nonreal factor vanish. On a reachable label $x$ the [three exponent-six copies](single-cubes.md#the-complement-identity) give $|F(\theta^{6m}x)|\ll3^{-m}$. Under this substitution the mixed real and nonreal components have eigenvalues of modulus $\theta^3>1$, and the component with both nonreal embeddings contracts. Reachable evaluations separate the finite-dimensional polynomial solution space, by the extension formula. Thus the polynomial iterates tend to zero, excluding the expanding components. The remainder is $F(x)=(\tau x)^* H(\tau x)$ with a complex matrix $H$. For $b_0=1$, (3) makes $H$ scalar by sign changes and cycling. For $b_0=-1$, $R^*HR=-H$ restricts the support to off-diagonal positions incident with index one. The same holds for each index by $S^* H S=-H$. This leaves only $d=2$, where the two off-diagonal entries are opposites. This is exactly the line of $Y$. The all-zero start is immediate.

### Removing the factors

Use the deviation $f=p-q$ from Born, of total zero at every history. If (1) was imposed on $p$, first append a factor with multiplier one so it also holds for $f$. Fix any one factor to remove and apply all the others on pending disjoint gates $I$ to obtain $u_I$ on the unused wires and all their continuations. Here and below for a subset of marked gates we use precisely their assigned factors. This signed law has bounded sum of absolute values by expansion. It conserves each single operated total by subtraction, and each further gate multiplies spectators by the removed multiplier. The preceding classification therefore removes every multiplier other than $1,-1$ one at a time.

Suppose a minus multiplier remains and omit one such factor. Write $I=D\sqcup B$ with multipliers $+1$ on $D$ and $-1$ on $B$, where $k=|B|$. In dimension two the only remaining possibility is $u_I(j)=c_IY(x_j)$. The following argument rules it out. For any $k+1$ disjoint minus gates $L$ in addition to $D$, apply the full product to the zero total of $f$. The untouched terms vanish by the hypothesis, each block of $D$ cancels by its own operated total, and a block of $L$ contributes twice its input value after taking the other differences. Thus
$$
               \sum_{g\in L} u_{D\cup(L\setminus\{g\})}(A_g)=0,    \tag{4}
$$
where $A_g$ denotes the inputs. This step uses no comparison on a union of blocks.

If $u_{D\cup B}$ is nonzero at some wire, its label has $Y\ne0$. By splitting on that wire and its descendants, make at least $2k+1$ available extra gates on disjoint wires with $Y\ne0$, leaving $D$ and $B$ pending. All children have nonzero $Y$ since each one is a nonzero scalar times a determinant-minus-one real orthogonal map. We can keep $u_{D\cup B}$ nonzero throughout, splitting a nonzero reading at each step and using its single total. For these extra gates use singleton splits.

At this advanced base form a pool of $B$ and the extra gates. For every $k$-subset $J$ of the pool, write $c_J$ for the coefficient of $u_{D\cup J}$ on its complement, determined since some extra wire remains. Put $y_g=\sum_{i\in A_g}Y(x_i)$. Then (4) gives
$$
                  \sum_{g\in L} y_g c_{L\setminus\{g\}}=0
                  \qquad (|L|=k+1).
$$
Fix the part of $L$ consisting of gates with $y_g=0$. For a fixed such part $Z$ of size at most $k$, divide by the product of the nonzero weights in $L$. On the remaining $n\ge2k+1$ gates with nonzero weights this says that the numbers
$$
             c_{Z\cup J}/\prod_{g\in J}y_g,\qquad |J|=l=k-|Z|,
$$
sum to zero over all $l$-subsets of each $(l+1)$-subset. They vanish. Indeed for the upward sum operator $U_l$ on subsets one has $U_l^* U_l=(n-2l)I+U_{l-1}U_{l-1}^*$ by counting diagonal and single-exchange entries, taking the last term zero at $l=0$. This contradicts $c_B\ne0$. Hence the minus factor can be removed. Continue until only ordinary differences remain. The [complement identity](single-cubes.md#the-complement-identity) and its descent give $f=0$. $\square$

### Zero multipliers and the scalar case

Suppose (1) includes zero multipliers. The first removal argument still discards all nonzero multipliers other than $1,-1$, since only the *omitted* multiplier must be nonzero. In dimension one it also discards $-1$. Thus we have
$$
                    T_J\Delta_D f(j)=0
                    \quad (|J|=m,\ |D|=s)
$$
for every disjoint family, where $T_J$ performs every gate of $J$ and $\Delta_D$ takes the ordinary differences.

Here is a reduction valid in any dimension under this last hypothesis. If $s>0$, fix $s-1$ pending difference gates and write $w$ for their mixed difference on the complement. Its total is zero throughout that complement by the [complement identity](single-cubes.md#the-complement-identity), including the empty difference because we used $f$. For any $m$ disjoint gates $J$ inside the complement, $T_J w$ protects every further spectator there. At each base it therefore reads $c_J |x|^2$ on the remaining wires. If there is a nonzero remaining wire we can split it to give at least two, without changing $c_J$ by the operated total. Choose one additional singleton gate $h$, leaving a nonzero spare. In the distribution after all $m+1$ gates, the spare identifies the coefficients of all $m$-subfamilies, since the last gate protects it in each of these signed laws. Also each output block has total $c_J$ times its squared size by doing it last. All remaining entries have the same coefficient. The total of $w$ is zero, hence $c_J=0$. This removes one ordinary difference and leads to $T_J f(j)=0$ for all $|J|=m$.

For $d=1$ and $m>0$, fix $m-1$ such disjoint gates $I$. On their complement $u=T_I f$ has the property that **every spectator becomes zero** under each further gate. Moreover $u(j)\ge-q(j)$ because it is an actual deviation, with $q$ normalized on the whole experiment. We show $u(j)\ge0$ for every remaining wire.

Apply the first-slot split to $x$. For each daughter separately take a fresh continuation splitting just that daughter by the same split. The nine second-level readings, evaluated on three different histories, sum to $u(x)$ by the operated tests. In the continuation through $b x$ the output $b^2 x$ coincides with the untouched $cx$ from the first step, since $b^2=c$ and $S=1$. Thus that second-level reading is zero. Its Born weight is $\theta^{-4}q(x)$. Repeat the two-level experiment separately from each retained term, omitting this one zero term every time. After $l$ repetitions the remaining terms sum to $u(x)$, and the sum of their Born weights is $(1-\theta^{-4})^l q(x)$. Taking the lower bounds and then the limit gives $u(x)\ge0$.

Finally add one singleton gate on the chosen wire to $I$. After all $m$ gates the untouched deviations vanish, and every output block has nonnegative total deviation by doing it last and applying what we just proved to the other $m-1$ gates. Normalization forces each total to be zero, including the one equal to $u(x)$. This removes a zero multiplier. Induction proves the scalar claim. The identity $b^2=c$ still holds in higher dimension, but the two rotations in the first-slot path are $S^2$ against the spectator's $S$. The equality of the labels is then unavailable for a general vector.

### Counting the three kinds of gate independently

There is a stronger version of (1). Let $t(g)$ indicate whether just the first input, just the second, or both inputs are nonzero. Each $z_i$ may be an arbitrary function of $t(g_i)$ with three nonzero complex values. In dimension one every function of the three types is allowed, including functions with zero values.

In particular the conclusion holds on families for which the reading on each cube is
$$
                \sum_{\chi} P_\chi(\mathbf 1_J)
                         \prod_{g\in J}\chi(t(g))
$$
with uniformly bounded degrees and a fixed finite collection of nonvanishing functions $\chi$ on the three types. Use one more than the degree bound in factors for each $\chi$. This includes arbitrary fixed periods in the three counts separately by finite Fourier expansion. It also includes readings whose dependence on the three counts comes from commuting invertible finite-dimensional linear maps, fixed across all cubes. Indeed on each simultaneous generalized eigenspace each power is a scalar power times a polynomial in its count by the finite binomial formula. Restricting the maps to permutations gives finite reversible counters.

Here are the modifications to the proof. For the omitted factor let the spectator multiplier be $z(t)$ and put $b_t=1/z(t)$. Undo the spectator changes by multiplying by the product of the $b_t$ along the circuit. This is well defined since disjoint interchanges preserve types. The transformed operated equations multiply the old block totals by $b_t$. The duplicate transfer works because nonzero scalar copies preserve all types. Weight the leaves by $b_{01}^{-d_s}$ since $E$ uses only second-slot splits, and use $b_{01}^{-2m}$ in the lattice extension. Equation (2) holds with $b_{11}$ on pairs of nonzero arguments. The equations with a zero argument hold with the corresponding single-input multipliers.

To check polynomiality with the puncture, apply the four differences to the mixed equation when $x,x+v,\ldots,x+4v$ are nonzero, choosing $y$ outside the finitely many shifts that would make a second argument zero. Thus $\Delta_v^4 F(x)=0$ on each such progression. Choose a lattice basis. On any coordinate line with another coordinate nonzero this gives an ordinary cubic or lower. Interpolate on the grid $\{1,2,3,4\}^{\operatorname{rank}M}$ and vary the coordinates in turn to reach any nonzero lattice point, setting a prescribed nonzero coordinate first. The rank is at least three. The resulting polynomial has total degree at most three by restriction to lines through the origin at positive integral parameters. The mixed equation holds as a polynomial identity by density away from its finitely many exceptional linear subspaces. Its polynomial value at zero agrees with $F(0)=0$ by comparing at $Sx=Ry\ne0$, where exactly one output is zero. Now putting either input equal to zero in the polynomial identity proves that all three multipliers agree unless $F$ vanishes.

Consequently each nonconstant factor with three nonzero values can be removed first, exactly as in [the removal argument](#removing-the-factors). This proves the extension for nonvanishing multipliers.

### Scalar labels and finite counters with transient states

It remains to remove a factor with *some but not all* values zero in dimension one. This also handles finite counters that can forget their states. In fact suppose on every cube the reading has the form
$$
                     \ell \left(\prod_{g\in J} M_{t(g)}\right)v
$$
for fixed commuting complex matrices and possibly cube-dependent $\ell,v$. Simultaneously triangularize the three matrices over $\mathbb C$. This follows by finding a common eigenvector and inducting on the quotient. For upper triangular matrices of size $r$ take $z_i(t)$ to be their $i$-th diagonal entries. In (1) the matrix product has factors $M_{t(g_i)}-z_i(t(g_i))I$. Acting from the right, factor $i$ maps the first $i$ coordinate directions into the first $i-1$. Thus the product is zero, with no invertibility requirement. This covers a fixed finite set of states with three commuting deterministic updates, acting by matrices on the state basis.

Write $u$ for the signed law on the complement in the factor removal argument. It is bounded in total variation and conserves single totals. Its three spectator multipliers are now allowed to vanish. Call a gate type *erasing* if its multiplier is zero. An output of an erasing gate reads zero if its label can be produced by nonerasing gates on the old spectators alone. Indeed, first produce that label and do the erasing gate last. In the reverse order the marked reading is multiplied by nonzero numbers. The same reasoning applies if we must also refine the marked output by a nonerasing split tree and each resulting leaf can be matched to a spectator descendant. Fix the refinement tree. For each leaf separately use the disjoint spectator circuit matching that leaf. The two circuits may be interchanged, so the equal leaf reads zero after the matching operations, and hence before them because their multipliers are nonzero. This holds on the same refined list for every leaf. Undo the tree one split at a time. Each last parent reads zero by its single operated test, and all untouched zero readings stay zero on undoing a nonerasing split.

**Exactly one unary type erases.** Two labels differing by a factor $\pm\theta^j$ have matching descendants under first-slot splits, and two differing by $(-\theta)^j$ have matching descendants under second-slot splits. More precisely, after sufficiently many splits on one label every leaf can be produced from the other. The first-slot semigroup contains both signs of every sufficiently high power since $a,c$ have exponents three and four and $b$ contributes a minus sign. The second-slot semigroup contains $(-\theta)^j$ for every sufficiently large $j$.

Suppose some reading is nonzero. Split it once by the nonerasing type and follow a nonzero child, reserving one sibling. Repeatedly split the chosen nonzero reading by the erasing type and follow any nonzero child. If first-slot splits are nonerasing the first such step is impossible by matching against the reserve. Otherwise distinguish the two classes modulo powers of $-\theta$ along this path. The reserve starts in the chosen class. A first-slot split gives one child in the same class and two in the opposite class. After any switch of class a sibling of the new class remains available, and the old class already had a reserve. Thus the next step is impossible as well.

**Both unary types erase.** Mixed gates have nonzero multiplier. Use first-slot splits only on the chosen path. A letter $0,1,2$ selects the daughter with coefficient $a,b,c$, respectively. For each prefix in the following table, every child in the next split matches an old spectator or a label obtainable from old spectators with at most two mixed gates. Hence those three readings vanish. The five prefixes meet every path by depth two, so the operated tests give zero at the root.

| Prefix | Child 0 | Child 1 | Child 2 |
|---|---|---|---|
| 0 | 100 | 01 BC0 | 01 CB0 |
| 1 | 01 AB2 | 1 | 01 CB1 |
| 20 | 320 | 022 | 21 A01 |
| 21 | 21 B30 | 3 | 01 2C1 |
| 22 | 03 2C1 | 01 2C1 | 03 2B0 |

Number the retained siblings from zero by age, oldest first, preserving row order at each split. A single digit uses that sibling. A word $ijk$ takes output $k$ on ordered inputs $i,j$. A prefix $ij$ before a space first makes the three outputs A, B, C on those inputs, replacing them in the available pool. The table follows by $\theta^3=\theta^2+1$, with all details in the [exact checks](check_disjoint_total.py).

**Only mixed gates erase.** Use first-slot split paths. If any reading is nonzero one can follow nonzero children to any depth. For a sufficiently deep such path ending at $y$, the unused sibling at the first step can supply as many fixed copies as needed of each $\pm\theta^j y$ for $-4\le j\le10$. Indeed the ratio to that sibling is a signed power with large exponent. Make a fixed number of identical copies of the sibling times a common power by choosing permutations of the same letters, then pad the exponents separately. All these preparations use first-slot splits and scale the old reading by a nonzero factor.

At this common list write $u(t)$ for a reading at a label $t$. Put $D=a-b$. For the needed scalar multiples $v$ of $y$ use
$$
 G(v,-v)=(v,v,0),\qquad G(av,bv)=(Dv,0,cv),\qquad
 G(Dv,-av)=(\theta^6v,-\theta v,\theta^6v).
$$
In the first gate both outputs $v$ match spare copies, so $u(v)+u(-v)=0$. In the second gate $cv$ matches a spare. For $Dv$ do the third gate next. Each of its outputs has a spare and its second input has zero reading after the second gate. Hence $Dv$ had zero reading too. Thus $u(av)+u(bv)=0$, giving $u(\theta^3 v)=u(\theta^2 v)$. Taking $v=\theta^j y$ for $-2\le j\le1$ shows $u(y)=u(\theta y)=\cdots=u(\theta^4 y)$.

Now split $y$ in the first slot. The spares give output total $z(10)(1-1+1)u(y)$, since the three labels are $\theta^3y,-\theta^2y,\theta^4y$. The operated test therefore gives $z(10)=1$. Each daughter has the same absolute reading as $y$. We may discard the preparations of spares for this conclusion, since all of their steps protect spectators. The argument works at every deeper path, using the same original sibling in a separate comparison. For each leaf commute every split off its path to the end, where the spectator multiplier is now one. Hence a full tree of any depth below $y$ has every leaf carrying that nonzero absolute reading. This contradicts the uniform bound in total variation.

These cases remove all partially zero factors before the [identically zero case](#zero-multipliers-and-the-scalar-case). The scalar finite-counter conclusion follows.

## A matrix experiment where parity survives

In the [matrix version of the experiment](causal-histories.md#experiment-and-result), take two rows and two columns. For a matrix $X$ let $Y_1(X),Y_2(X)$ be the preceding $Y$ on its two columns. If $A$ is the pair of inputs and $A'$ the outputs, then
$$
                      Y_j(A')=-Y_j(A)
$$
in additive notation. Indeed the two columns of gate coefficients are orthonormal at the marked embedding before the row rotations, while both row rotations have determinant $-1$ and negate $Y$. Let $M=\sum_X \|\tau X\|_{\rm F}^2$ on the initial list and $v(X)=(Y_1(X),Y_2(X))/M$. On a history of $N$ nontrivial gates, ending at $L$, set
$$
 p_H(X)=\frac{\|\tau X\|_{\rm F}^2}{M}
             +(-1)^N \det\left(v(X),\sum_{U\in L}v(U)\right).
$$
These are normalized by alternation. Since $\|v(X)\|_1\le \|\tau X\|_{\rm F}^2/(2M)$, they lie between $3/4$ and $5/4$ of the displayed Frobenius probabilities. Simultaneous equalities and disjoint interchanges hold. The operated correction is the determinant of the operated and spectator sums times $(-1)^N$, unchanged since the first sum and the sign both reverse.

Take two copies of $X$ supported in the first column with entries $1,\theta$, and one $U$ supported in the second with the same entries. Split one $X$. The correction at the untouched $X$ reverses its nonzero sign, so this is no spectator-preserving law. On every disjoint cube the correction is parity times a polynomial of degree at most one, since the sum of the $v$ changes additively. The theorem for vectors excludes this same mechanism there. The unrestricted single-test question for vectors remains open.
