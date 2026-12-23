# The exterior interaction of arbitrarily many separated BFSS particles

We start from the physical matrix Hamiltonian at any fixed finite size. In the region where all eigenvalue positions are separated, the entire interaction before weight twenty can be put in a particularly simple form. There is just the **sum of the two-color weight-eleven vertices**, with their full relative spin action. This includes the unbalanced region in which one separation is arbitrarily large compared with another. The result is local in position and does not discard the channels containing bound composites.

## 1. The interaction and a uniform charge estimate

Take $N\ge2$ distinct singletons. Use trace-orthonormal positions $c$ with total trace removed, $r_{ij}=|x_i-x_j|$, $b=\min_{i<j}r_{ij}$. Use $h=-\Delta_c/2$ and the [free relative charges](BFSS-Many-Center-Division.md#1-the-division-theorem) $D_v$ with the grading of the full relative spin space. Transforming to the pair Jacobi coordinate
$$
             y_{ij}=(x_i-x_j)/\sqrt2
$$
uses the same orthogonal transformation on the relative fermions. Write $V_{ij}$ for the [two-color vertex with polynomial numerator](BFSS-Transfer-Residue.md#theorem-1-removal-of-extra-transfer-denominators) in that variable, tensor identity in the other center variables. Thus its momentum kernel in this coordinate can be taken to be $P(p',p)/(p'-p)^2$, omitting the spectator delta functions. A choice at $y_{ij}=0$ is unnecessary. In particular its complex transfer residue and normalization are fixed by the [two-color threshold collision](BFSS-Threshold-Amplitude.md#theorem-1-the-threshold-collision-operator).

### Theorem 1. The whole force before the first nonlinear charge equation

There is an exchange and rotation equivariant, formally isometric exterior lift $T$ in scaled normal variables, solving $HT=TK$, $Q_v T=T A_v$ as formal differential series for all sixteen physical charges. In homogeneous **weights** the answer is
$$
 \boxed{\begin{split}
 K&=h+\sum_{i<j} V_{ij}+K_{[20]}+K_{[23]}+\cdots,\\
 A_v&=D_v+\sum_{i<j} B_{v,ij}+A_{v,[19]}+A_{v,[22]}+\cdots .
 \end{split}}
 \tag{1}
$$
Each $B_{v,ij}$ is the corresponding two-color weight-ten charge, included by the graded convention. In particular the effective Hamiltonian weights $5,8,14,17$ all vanish. The lift of weight $3j/2$ has order at most $\lfloor j/2\rfloor$. Each coefficient of weight $w$ at derivative order $l$, with any additional $\alpha$ derivatives, is bounded by
$$
                        C_\alpha b^{l-w-|\alpha|}.
 \tag{2}
$$
For lift coefficients this means oscillator norms of any fixed finite order. The constants can depend on size and the truncation order.

There is also an estimate for the actual differential lift. Let $I_m$ use indices $0\le j\le m$, with cutoff in the [perpendicular slice](BFSS-Unequal-Separations.md#2-a-uniform-perpendicular-slice) and a smooth cutoff away from small separations. For smooth compactly supported exchange waves in $b\ge 2$ take the latter cutoff identically one there. Then, writing $B_v=\sum B_{v,ij}$, for unit $v$,
$$
 \left\| \big(Q_v I_{12}-I_{12}D_v-I_5 B_v\big)f\right\|
     \le C\sum_{l=0}^7\| b^{l-19}\nabla^l f\| .
 \tag{3}
$$
The signed sum of pair interactions in (1) uses no combinatorial averaging. The same quotient normalization occurs on the two sides of the lift.

The weight twenty equation contains the term $[B_v,\sum V_{ij}]$. Our result leaves that equation open. A local description on distinct centers alone does not give the physical breakup probability.

## 2. Simultaneous elimination of the fast space

We give uniformity details since an expansion restricted to comparable separations would not identify the pair forces by cluster limits. Use the [symmetric charge formula](BFSS-Unequal-Separations.md#3-a-symmetric-expression-for-the-charge) with no internal tuples and normal coordinates $t_{ij}=\sqrt{r_{ij}}z_{ij}$. The fast space is neutral for the residual color torus. The leading charge $E_v$ has weight $-1/2$. Its square for unit $v$ is the sum of the pair number operators with frequencies $r_{ij}$, its kernel is the common product line $\chi$, and its reduced inverse has norm $O(b^{-1/2})$ in fixed oscillator norms. These facts use [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*, Section 4.2 and Proposition 2.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), with the [uniform inverse estimates (5)–(7)](BFSS-Unequal-Separations.md#4-the-fast-line-uniformly-over-all-shapes). Include the slow spin space in the domain of $\chi$.

Index the full charge by $j\ge0$ at weights $-1/2+3j/2$ and the Hamiltonian at $-1+3j/2$. Normal reflection gives parities $(-1)^{j+1}$ and $(-1)^j$ respectively. In the charge after $E_v$, a normal variable divided by a separation adds $3/2$ to weight. The quadratic bracket has weight one and the horizontal center charge has weight one. The vertical velocity linear in the normal, paired with its derivative, and the leading spin generator also have weight one. Every charge coefficient at $j\ge1$ satisfies (2) between oscillator spaces with a finite loss. Indeed apply the [flag inverse and triangle estimates (8)–(9)](BFSS-Unequal-Separations.md#5-bounds-for-the-remaining-coefficients) at each Taylor degree. They bound the leading terms by $b^{-1}$ and additional degrees by $b^{-3/2}$ each with polynomial oscillator losses. A right center derivative saves one power and each base derivative costs one. The same bounds apply to remainders at the first omitted weight on the tube $|z|<\epsilon b$, by the finite inverse expansion there. The compression of the index-one charge is $D_v$ by [the diagonal calculation](BFSS-Unequal-Separations.md#6-compression-on-the-internally-commuting-locus).

The formal recursion with $\chi^*T_j=0$ for $j>0$ is that of [the two-body common-space construction (6)–(8)](BFSS-Exterior-Charges.md#3-a-single-slow-space-for-all-the-charges). It uses the inverse of the leading Hamiltonian on the complement to get $HT=TK$ and $[H,Q_v]=0$ to infer $Q_vT=T A_v$ for $A_v=\chi^*Q_vT$. The latter follows because the complementary first nonzero coefficient of $Q_vT-T A_v$ would be killed by the invertible leading Hamiltonian there. Thus $A_v^2=K$ for unit $v$, $[A_v,K]=0$. The proof uses the full neutral fast fiber and works unchanged for several frequencies. Work first at a fixed shape, where all inverse operations take finite oscillator polynomials to finite oscillator polynomials. The order estimate on $T_j,K_j$ (except $K_2=h$) follows by the same induction. The index-one Hamiltonian has no slow derivatives because the free derivative anticommutes in principal symbol with $E_v$. At index two the second-order part is precisely the free scalar symbol. At index three it is absent, since the first slow metric correction is quadratic in $z$ divided by separations. In fact the velocity of the centers in [the differential of the slice](BFSS-Unequal-Separations.md#2-a-uniform-perpendicular-slice) differs from the free projection by order $|z|/b$ on off-diagonal variations and order $|z|^2/b^2$ on diagonal ones. All further Hamiltonian terms have order at most two. In the recursion the free second-order symbol occurs in a commutator, gaining one order. This proves the stated count. The charge at index $j>0$ in $A_v$ has order at most $1+\lfloor(j-1)/2\rfloor$ by compression. Only odd charge indices and even Hamiltonian indices survive by normal parity.

To obtain **uniform** estimates, compute the very same coefficients before isometric normalization by using a fixed unit charge instead of the Hamiltonian. At index $j\ge1$ put
$$
 C_j=\sum_{m=1}^j Q_{v,m}T_{j-m}
                 -\sum_{m=1}^{j-1}T_{j-m} A_{v,m},
 \qquad A_{v,j}=\chi^* C_j,\qquad
 T_j=-(E_v)^{-1}_\perp C_j .
 \tag{4}
$$
All subscripts without brackets are indices here. The simultaneous solution just obtained satisfies (4), which determines it uniquely. This avoids multiplying a remainder by the largest frequency. The reduced inverse, including its base derivatives, has the bounds of (2) at weight $1/2$. Induction proves (2) for $T,A_v$, then for $K$ from $A_v^2$. Products and formal adjoints obey the same rule by Leibniz. As in the cited construction normalize on the right by $(T^*T)^{-1/2}$. The corresponding conjugations of $A_v,K$ preserve all the bounds, with the scalar commutator used for the leading $h$. We have a formally isometric lift, formally self-adjoint effective operators, and $K_2=h$.

## 3. The two-color exclusions at weights fourteen and seventeen

Here we prove a local vanishing criterion specific to the irreducible relative spin of one pair. Let $M$ be rotation invariant of integral weight $w$ and order $d\le7$ on $\mathbb R^9\setminus\{0\}$, with
$$
      [D_v,M]+[C_v,h]=0,\quad
      w>9,\quad w-9+2>d
 \tag{5}
$$
for homogeneous $C_v$ of weight $w-1$. Then $M=[h,X]$ for an operator of weight $w-2$ and order $\le d-1$.

Extend the coefficients through the origin by finite parts. In Weyl momentum variables the kernel $M(q,a)$ is a polynomial of degree at most $d$ in $a$. Its degree-$l$ coefficient has transfer degree $w-9-l$ up to a logarithm times a polynomial. At each $l$ the angular expansion is finite by rotation covariance, as in [the two-transfer argument](BFSS-Transfer-Residue.md#2-information-at-the-real-forward-pole). The transform of the possible point-supported defect in (5) is polynomial. On $a\cdot q=0$ for $q\ne0$, we therefore have
$$
 D_v(a+q/2)M-MD_v(a-q/2)=\text{polynomial in }a,q.
 \tag{6}
$$
Separate $M$ into rational powers with denominators powers of $q^2$, terms of this kind times $|q|$, and the logarithmic part. After rescaling $q$ along real rays the logarithmic coefficient in (6) must vanish separately. The half-power part must also vanish separately in (6), by parity under $q\mapsto-q$ at each radial degree with $a$ fixed. Each of those two parts of $M$ thus intertwines on shell, so is zero on shell by the [rank-sixteen ray bound](BFSS-Many-Center-Division.md#lemma-2-degree-along-a-ray-in-the-shell) at real nonzero transfer.

Write the remaining on-shell kernel as $P(q,a)/(q^2)^m$ with $P$ polynomial, of total degree $w-9+2m$ and mean degree at most $d$. Suppose $m\ge1$. Multiplying (6) by $(q^2)^m$ gives an identity on the complex incidence hypersurface $a\cdot q=0$, by polynomial continuation from its real regular points. At a nonzero null $q$ and $a\perp q$ with $a^2\ne0$,
$$
 D_v(a+tq/2)P(tq,a)=P(tq,a)D_v(a-tq/2)
 \quad\text{for all }t .
$$
If this polynomial in $t$ is nonzero, its first nonzero coefficient commutes with all $D_v(a)$, hence is scalar by irreducibility. Its trace is nonzero. But $\operatorname{Tr}P(tq,a)$ is constant in $t$. Indeed the complex rotation group fixing $a$ contains transformations scaling $q$ by every nonzero factor, by scaling a dual null vector inversely. Rotation invariance of the polynomial trace extends to this group by the complexified infinitesimal identities. And $P(0,a)=0$ by $w-9+2m>d$. This is a contradiction.

Thus $P$ belongs to $(q^2,a\cdot q)$, a prime ideal by [the incidence calculation](BFSS-Transfer-Residue.md#3-extending-from-perpendicular-pairs). Reducing modulo $a\cdot q$ cancels a power of $q^2$ without increasing mean degree, by the two separate gradings. Repeating proves that the on-shell kernel is polynomial. For every $l$ the Fourier transform of the [compatibility polynomial (3)](BFSS-Pair-Locality.md#2-equations-on-the-obstruction-to-division) is therefore polynomial away from $q=0$, since its substitution has $a\perp q$ and one can compare degrees in $a$. Its inverse transform on the punctured position space can only be polynomial, from possible distributions supported at zero transfer. Its degree is $-w$, so it is zero. The [ray division formula](BFSS-Many-Center-Division.md#4-integrating-the-equations-without-crossing-a-collision) now proves the claim. In particular it applies at $(w,d)=(14,5),(17,6)$. The inequality in (5) fails at $(11,4)$ precisely for a simple pole.

## 4. The limit with just one pair at finite separation

For the construction of Section 2 keep $y_{ij}$ in a compact subset off zero and send all other separations to infinity proportionally to a common parameter, with distinct limiting positions after merging $i,j$. Include bounded translations in all Jacobi variables. We show that the effective operators have limits with all derivatives, given by the two-color construction on that pair and the free spectator operators. The verification matters because a flag rotation inside the pair acts also on oscillators joining the pair to spectators.

Call the pair near and all other edges far. Use smooth local frames of the perpendicular planes with the same limiting choice on the two edges joining $i,j$ to any one spectator, orienting both from the pair. At fixed Taylor index all oscillator polynomials used in (4) have bounded degree. In these variables:

* The ground section factors into the near section and far unit ground sections with limiting directions independent of the bounded base translations. Every positive base derivative of the far sections tends to zero. The far product in the limit is invariant under unitary changes within the merged pair. Indeed first take equal directions and equal frequencies on the two edges to each spectator. This is the scalar-center ground line for the merged block, invariant by [the neutral fast construction](BFSS-Unequal-Separations.md#4-the-fast-line-uniformly-over-all-shapes) and block equivariance. Equivalently the line is unique, the special unitary group has no character and the central action is neutral. The ratio of the two frequencies tends to one in our frames.
* On bounded levels the fast inverse on a state with a far excitation has norm tending to zero, by the frequency sum and the square identity. On the far ground subspace it is the near reduced inverse. The statements hold with bounded base derivatives by diagonalizing the pair number operators in smooth frames. For a fixed excited list the denominator is a positive linear combination of frequencies, and the numerator has at most one square root of a frequency of an excited pair. Differentiated frame changes of far pairs tend to zero, and near changes act only on the near space. The limiting operations used on the far vacuum thus coincide with the two-color ones.
* In the coefficient velocities of [the perpendicular slice (2)](BFSS-Unequal-Separations.md#2-a-uniform-perpendicular-slice) each far normal coordinate contributes $O(r_{\rm far}^{-1/2})$ and each far component of the flag velocity contributes $O(r_{\rm far}^{-1})$ in oscillator norms. At each Taylor degree the near component tends to its isolated two-color expression. This follows by expansion of the inverse flag matrix at zero normal coordinates. Any contribution returning from a far component has the inverse far length, and a far normal in a coefficient already tends to zero. The free center symbol splits orthogonally. The bracket multiplier with a far normal tends to zero. Horizontal transport and unitary changes of oscillator scale on far edges have coefficients tending to zero.
* The only further check in the [charge formula (3)–(4)](BFSS-Unequal-Separations.md#3-a-symmetric-expression-for-the-charge) is a far **normal derivative**, costing a square root of a far length. In $-P_\perp[w_\xi,z]$ a far flag velocity still gives decay. A near flag velocity producing a far output acts on a far normal to the same spectator, and the square-root frequency ratio tends to one. The limiting action is precisely minus the infinitesimal color rotation on these far coordinates. Its sum with the far part of $S(w_\xi)$ annihilates the limiting far ground product by the invariance above. This remains true in formal symmetrization. The limiting near velocity is independent of far variables, the rotation is divergence free, and the surviving outside Clifford component for a near flag velocity belongs to the near or diagonal sector. A far variation has vanishing near velocity in the limit. All other suppressed coefficients stay small under scaled oscillator differentiation, which is differentiation of polynomials of bounded degree. Base differentiation gives the same limits by the smooth formulas.

Thus applying every $Q_{v,m}$, $m\ge1$, to an input in the limiting far vacuum gives just the near formula with free spectator charge at index one. In (4) the free spectator derivatives commute through the limiting lift in the graded convention. Induction, including first any additional finite number of derivatives needed on earlier coefficients, gives the asserted limits. For a formal adjoint the limiting derivatives of the coefficients are the corresponding derivatives of the limits. Hence the normalization by $T^*T$ has precisely the two-color limit as well. In particular no dependence on spectator momentum remains in the corrections.

We record how a **division** interacts with this limit. Suppose a coefficient $M=[h,X]$ obeys the bounds (2) and $X$ is the quotient with the same type of bounds. Any sequence of the above translates of $X$ has a smoothly converging subsequence on compact subsets of $y_{ij}\ne0$ with arbitrary bounded spectator variables. A limit solves the commutator equation for the limit of $M$ and obeys (2) with minimum separation replaced by the near separation. There is only one such limit if the coefficients of $X$ have strictly negative degrees. The difference of two is a Killing tensor at each Weyl order, hence polynomial by [the factorial inner product argument](BFSS-Many-Center-Division.md#4-integrating-the-equations-without-crossing-a-collision). It tends to zero as the pair distance grows with all other variables fixed. This also proves convergence when the limit of $M$ is zero. In the general case the isolated pair quotient, tensored with identity, must be the limit whenever it solves the limiting equation with the stated bounds.

## 5. Removing all other forces through weight seventeen

Use weights in brackets. The first correction $K_{[5]}$ has order at most two and satisfies
$$
 [D_v,K_{[5]}]+[A_{v,[4]},h]=0,\qquad
 \{D_v,A_{v,[4]}\}=K_{[5]}\quad (|v|=1).
 \tag{7}
$$
By [local division at any number of centers](BFSS-Many-Center-Division.md#theorem-1-division-on-the-punctured-configuration-space) both terms are commutators with one skew-adjoint $X_{[3]}$, of order at most one. Replace the lift by $T\exp(-X_{[3]})$ and conjugate the effective operators accordingly. Both corrections vanish. At weight eight use the same argument with order at most three and $X_{[6]}$ of order at most two. The changes of lift preserve (2), isometry and the order counts since the commutator with $h$ adds at most one derivative. They keep the limits of Section 4, including the agreement with the isolated two-color choices, by uniqueness of the divisions at those weights.

We now have at each $w=11,14,17$ the linear equations
$$
 [D_v,K_{[w]}]+[A_{v,[w-1]},h]=0,\qquad
 \{D_v,A_{v,[w-1]}\}=K_{[w]}\quad (|v|=1).
 \tag{8}
$$
Indeed the first possibly nonzero product of two charge corrections has weight twenty, and the first corresponding commutator in $[A_v,K]$ has weight twenty-one. At weight eleven, order at most four, apply [pair locality](BFSS-Pair-Locality.md#theorem-1-no-irreducible-dependence-on-three-positions) using (2) and the limits in Section 4. This gives the sum of the isolated pair Hamiltonian coefficients plus $[h,X_{[9]}]$. Include in $X_{[9]}$ also the sum of the [two-color changes of lift](BFSS-Transfer-Residue.md#4-implementing-the-choice-of-lift) to put each pair into the single-denominator form in (1). This preserves the bounds since each term is a fixed homogeneous operator in the corresponding difference. Conjugation eliminates the commutator. The corresponding charge coefficient is exactly the indicated sum. Subtract it in the second equation of (8) after the conjugation. The residual anticommutes with $D_v$ and therefore commutes with $h$. Its coefficients have strictly negative degrees and must be zero by the same Killing tensor argument.

At weights fourteen and seventeen apply pair locality again, with orders five and six. Each limiting isolated pair term is itself removable by Section 3. The sum of these quotients and the many-center quotient removes the whole term. Again the charge correction disappears simultaneously. Conjugation by each of the weight-nine and higher quotients changes none of the other equations in (8), by addition of weights. Each quotient has weight $w-2$ and order at most $(w-2)/3$ for these three $w$. This proves (1) and (2), with formal adjoints, symmetry and weight counts throughout. In particular the force at order four in momentum can depend on the spin of a pair but cannot use a spectator as a free coefficient.

## 6. The estimate after truncation

Use a smooth regularization of the minimum separation on the distinct set, for example $(\sum_{i<j}r_{ij}^{-2})^{-1/2}$, comparable to $b$ with derivatives of order $m$ bounded by $C_m b^{1-m}$. Take the normal cutoff equal to one for $|z|$ less than a small multiple of this function, with the support still inside the slice. It is applied after all derivatives, and common to the lifts. Insert a smooth small-separation cutoff outside the set under test. The lift has physical charge domain on these tests by the product rule and normal decay.

Before normal cutoff the equations through charge index twelve are the formal identities already proved. On the right the free derivative has index one, so the product with $T_{12}$ is already of index thirteen. The next nonzero charge has index seven and therefore requires the lift through index five. The leading fast charge on the left uses $T_{12}$ at index twelve and has no Taylor remainder. Every uncanceled term therefore uses only the uniform bounds for indices at least one of the physical charge, or effective right products. At index thirteen the charge weight is $19$. Higher indices give at least as much decay at fixed derivative order. The left side and the free right product have order at most seven, and the remaining right product has order at most $2+4$. The coefficient estimates with normal moments from Section 2 give (3) for the interior, also for Taylor remainders by expansion through index thirteen. The cutoff commutator uses the physical first-order symbol. Its norm is bounded by a constant times the gradient of the cutoff. The slice velocities bound this by $C/b$ on the tube in physical coordinates. On its support $|t|\gtrsim b^{3/2}$, so arbitrarily many additional powers follow from fixed higher oscillator moments. The unitary density and quotient convention now give (3). $\square$

[Finite checks](checks/check_bfss_separated_forces.py) verify indices and derivative orders, the two missing pole ranges, decoupling of far normal rotations and the residue of the leading pair kernel on a complex null ray.
