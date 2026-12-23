# The unrestricted five-particle comparison at size three

### Theorem 1. Einstein production in operator norm

Take the relative undeformed BFSS model, incoming longitudinal momenta $(1,2)$, outgoing $(1,1,1)$, relative energy $k^2/2$. Restore the decoupled center spin, use the negative real size-two tail in the [Hessian convention](BFSS-Constituent-Exchange.md#3-moving-the-free-equation-to-a-pair-diagonal) and use **full labeled** angular norms. Let $\mathcal M_5$ be the [ordinary tree with all spin indices](BFSS-Five-Point-Tree.md), evaluated at unit Jacobi radius in constant transverse spin frames. Then for some $\nu>0$,
$$
 \boxed{\displaystyle
    B(k)=k^{27/2}\frac{i(2/9)^{9/4}}{8\sqrt6(2\pi)^{14}}\,
                           \mathcal M_5+O_{\rm op}(k^{27/2+\nu}).}       \tag{1}
$$
In particular the graviton component is the complete Einstein five-graviton tree, $\kappa^2=16\pi^5$, including its regular terms. With the positive tail convention the leading coefficient changes sign. In the outgoing quotient measure $d\Omega_{17}/6$ multiply the kernel by $\sqrt6$. As usual the statement concerns almost every small positive energy. Equality of leading kernels is almost everywhere, with no values specified on the exceptional sets.

We use [the operator-norm theorem](BFSS-Production-Norm.md) for the analytic limit. Its physical ingredients include the zero states and charge square of [OpenAI, Theorem 1.1 and Proposition 2.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). On the gravity side we use classical local supersymmetry as specified in [the tree proposition](BFSS-Five-Point-Tree.md#1-classical-input-and-formal-tree-argument). The new issue here is uniqueness. Neither the simultaneous double residue nor the real collinear limit alone would determine a five-point tensor.

## 1. What must be shown before angular recovery

Suppress the common center spin. Both tensors act as the identity there by the kinematic charges. Both relative tensors are even and obey all sixteen remaining Ward identities, on the physical side by taking the limit of the exact intertwiners. The identities hold for kernels by [square integrability](BFSS-Production-Kernel.md) and the tree formulas off the poles. It suffices here to use them locally off the poles. The resulting equality will give square integrability on the gravity side as well.

Work at arbitrary positive scale on
$$
                       n^2=p_i^2+r_i^2,\qquad
 a=\sqrt{2/3}\,n,\quad b_i=\sqrt{2/3}\,p_i,\quad
 r_i=(b_j-b_l)/\sqrt2,\qquad \sum b_i=0 .
$$
Here $a$ is the incoming singleton momentum, $b_i$ are final momenta and $i,j,l$ are distinct. Extend the unit kernels by degree two in transverse momenta, keeping the multiplier in (1) fixed. Name the possible tree divisors
$$
 A=n^2,\qquad L_i=r_i^2,\qquad
 D_i=(p_i-n)^2,\qquad X_i=(p_i+n/2)^2 .
 \tag{2}
$$
In order, the propagator squares for the two initial legs, the final pair opposite $i$, the incoming singleton with $i$, and the incoming size-two leg with $i$ are
$-3A,-2L_i,(2/3)D_i,(4/3)X_i$. The only possible products are
$$
             D_i X_j\ (i\ne j),\quad L_i A,\quad L_iD_i,\quad L_i X_i.
$$
This follows by disjointness of the leg pairs.

Let $\widetilde P$ denote the raw [Fourier formula](BFSS-Production-Kernel.md) before projection onto high incident degrees and before Clifford recovery. Its difference from the exact coefficient $\mathcal P$ is polynomial of degree at most three in $n$ at fixed final momenta on the incident quadric. Indeed their restrictions to input degrees at least four agree. This uses only the finite low-degree complement in the input, regardless of the angular complexity of the output. We carry such terms throughout as a remainder. We never impose the Ward equations on the high-input compression itself.

Use the homogeneous Fourier expressions for $\widetilde P$. For a single transfer $q=p_i-n$ or $p_i+n/2$ with $Q=q^2$, each component is a finite sum of rational functions with denominators powers of $Q$, possibly times $\sqrt Q$ or powers of $\log Q$, allowing also the state factor specified below. Indeed rotation covariance puts the direction tensors in a finite sum of harmonics. One may choose covariant sections, carrying the auxiliary charge label as well. For clarity about this assertion, the matched direct wave uses the equivariant ninth lift, the separated lift is equivariant, and the crossed slow solve uses the simultaneous constant solution with zero state pairing. Its fast solves use the inverse at ratio zero, linear in the charge label by the common square. The outgoing term uses only the constant completion and flux. Alternatively one may average the raw formula over simultaneous rotations of the choices and label before taking angular coefficients. The exact high-input operator is invariant, so the difference is still only in the low incident remainder. At fixed polynomial momentum orders the averaged angular tensors are equivariant functions on a sphere with values in a finite-dimensional representation. Their components have finite harmonic expansions by the rotation Casimir. For the state factor extract the explicit quadratic in $\widehat r_i$ first. Fourier transformation of each harmonic of degree $l$ at inverse radius power $m$ gives a harmonic polynomial times $|q|^{m-9-l}$, with a possible logarithm and polynomial contact at the exceptional degrees. This follows by homogeneous continuation, or the radial subtraction in the kernel theorem.

Before the possible state factor the resulting scale degree is $m-9+(10-m)+1=2$. The last unit counts an outside charge. At $m=9,10$ a change of overall scale in a logarithm adds a polynomial of total degree two, possibly multiplied by the state direction tensor. At fixed final momenta its incident degree is at most two. Thus these expressions give the required extension on all positive radii modulo the same low incident remainder. At $m=0$ we omit the null spectator delta as in the kernel theorem. We can consequently work on the homogeneous shell without introducing denominators from unit normalization.

## 2. Mixed transfers

In the independent-axis term of the Fourier formula the charge has a cubic numerator over one transfer square and the tail a quadratic numerator over the other. For the charge this follows directly from the degrees $3-j$ of the harmonics and the powers $1-j$ of the transforms in [the separated rule](BFSS-Production-Kernel.md#1-the-term-on-separated-positions). With the outside charge the numerator over $D_iX_j$ has degree six.

Its double residue equals that of the tree times the multiplier in (1). We detail why the [projected calculation](BFSS-Production.md#6-comparison-on-graviton-packets) applies prior to imposing any moments. At the tail pole set $z=\sqrt2(b_j+a/2)$, so $z^2=(4/3)X_j$. Multiplication by $z^2$ makes the inserted tail the cubic spin vector. On $z^2=0$ the intermediate free charge on the three momenta $a,b_j,-a-b_j$ therefore passes through that vector as $d(n)$ by [the null cubic identity](BFSS-Cubic-Sewing.md#3-massless-spaces-and-the-number-of-invariants). The two outside charge placements now give the anticommutator of the free triple charge with the active pair charge correction. Its residue at $D_i=0$ is the force residue by the [separated square equation](BFSS-Separated-Forces.md). The same holds in the adjoint order used on the test wave by formal isometry. Extending the active position identities by finite parts can add only polynomials in the active transfer, killed by taking this second residue. This proves precisely the double-residue reduction to (1) of [the projected production calculation](BFSS-Production.md#1-result), with all spin indices.

In that computation the labeled insertion for the negative tail satisfies $z^2 J_i(z)=+(2\tau_3/\sqrt2)\mathcal V_3$ on the pole and the force numerator divided by two is $-\tau_4$ times the four-point residue. Here
$$
   \tau_3=\frac{2^{-9/4}}{4(2\pi)^5},\quad
   \tau_4=\frac{2^{-9/2}}{4(2\pi)^{10}},\quad
   \tau_5=\frac{(2/9)^{9/4}}{8(2\pi)^{15}} .
$$
Together with $-2\pi i (2/\sqrt3)^9/\sqrt3$ the multiplier is $2\pi i\tau_5/\sqrt6$ by $2(2/\sqrt3)^9\tau_3\tau_4=\tau_5$. Both residue rules are full spin identities by [cubic sewing](BFSS-Cubic-Sewing.md) and the [ordered transfer](BFSS-Double-Transfers.md#2-coefficients-and-the-sequential-pole). The tree cuts use exactly these tensors.

The difference over each $D_iX_j$ therefore splits into single denominators with degree-four numerators. Indeed the [prime double incidence ideal](BFSS-Production.md#6-comparison-on-graviton-packets) is generated by the two transfer squares and the shell. Homogeneous division gives the assertion on the shell. No angular projection is needed in this step.

## 3. Choosing the tree representatives on the pair cuts

Fix $i$ and omit it from $p,r,L,D,X$. Let $Y_2(r)=r^2Y(\widehat r)$ in the normalization of [the collinear theorem](BFSS-Collinear-Production.md). Denote tensor insertion of this spin vector by $\mathscr I(r)$. On $L=0$ the pair cut of the tree, including the multiplier in (1), has numerator
$$
                   \mathscr I(r) S_{\rm tree}(p,n) .
                                                               \tag{3}
$$
Indeed the final cubic has exactly this quadratic dependence, in a constant Jacobi spin frame, by (1) of cubic sewing with the arrow reversed. The remaining four-point tensor is evaluated on $p^2=n^2$. Choose its polynomial diagram representative, including the constant from the cubic and $-1/2$ from the propagator, in the form
$$
       S_{\rm tree}=N_2+N_{4,A}/A+N_{4,D}/D+N_{4,X}/X,
                                                               \tag{4}
$$
where subscripts give total degrees. The four-point channels restricted to $p^2=n^2$ are exactly those in (4) up to constants. In particular both plus components of the spectator and the merged pair are nonzero. We can take $N_{4,A}$ of degree at most two in $n$ at fixed $p$. On $A=0$ its value is the sewing of the two cubics, a quadratic in each variable separately since the total transverse momentum is zero. Use this product as the extension. The difference vanishes modulo $(p^2,n^2)$, a prime ideal of two independent quadrics, and hence is a multiple of $A$ on the four-point shell. Absorb the quotient into $N_2$.

Subtract $\mathscr I(r) S_{\rm tree}/L$ for every final pair from the normalized tree. The remainder has only single transfer denominators, a possible single $A$, and polynomial terms. Here is the division detail. Modulo $L$ the shell ring has the two relations $r^2=0$, $p^2=n^2$. In this ring $A,D,X$ are distinct primes. For $A$ this follows from the separate null cones. For $D$ or $X$ write $q=p-c n$ with $c=1,-1/2$. At $q^2=0$ the remaining equation is
$$
             2c q\cdot n+(c^2-1)n^2=0 .
$$
For $c=1$ this is a hyperplane bundle over the punctured cone. For $c=-1/2$ a translation of $n$ by a multiple of $q$ turns it into a null cone. In either case $q=0$ gives no extra component by dimension, and the complete intersections are generically smooth, hence reduced. Adjoining the independent $r$ cone preserves integrality. Clear the three denominators in the vanishing residue, then reduce modulo each prime. Its individual numerator vanishes modulo that prime and $L$ on the shell. Thus each term over $L$ times a second denominator splits into two single terms. The remaining total numerator over $L$ vanishes modulo $L$. This proves the assertion, preserving homogeneous degrees.

The remaining $N_4/A$ may likewise be reduced to a low incident polynomial and a total quadratic. Indeed on $A=0$ the full initial residue sews the incoming cubic to a four-point tensor depending only on final momenta, and has incident degree at most two. The subtracted terms have that same bound there by the choice in (4). At generic final momenta on $p^2+r^2=0$, the restriction of $N_4$ to the cone $n^2=0$ consequently has incident degree at most two. To make the division explicit, expand in homogeneous harmonics of $n$ modulo $n^2$. The coefficients above degree two vanish on $p^2+r^2=0$ and are divisible by that quadric. This follows by scaling each null $n$ and using injectivity of harmonic restriction to the null cone. Off the cone the discarded multiples of $n^2$ or $p^2+r^2$ give quadratic polynomials after division by $A$ on the shell. What remains over $A$ has degree at most two in $n$ for fixed final momenta at positive energy. It belongs to the low incident remainder.

## 4. From real collinearity to the whole pair divisor

On the physical side the only extra denominator in $r$ in the same transfer group comes from the state term. It can be written
$$
                  \frac{\mathscr I(r)}{L} S_{\rm phys}(p,n)      \tag{5}
$$
plus terms polynomial in $r$ with spectator coefficients. Indeed [the flux identity (2)](BFSS-Collinear-Production.md#1-the-internal-flux) gives the insertion. In the outside charge the spectator part passes through it and the relative part acting on $Y_2(r)$ is divisible by $r^2$ by the same free tail equation. The source $F_{10}$ here has no outgoing pair momentum. In particular the coefficient in (5) is independent of $r$ even off the pair divisor. It is a sum of terms with the single transfers $D,X$ described in Section 1.

On the real equal-radius shell $p^2=n^2>0$, the difference $S=S_{\rm phys}-S_{\rm tree}$ is polynomial of incident degree at most three at fixed $p$. To see this use the high incident inputs first. Take $p\to e$ and $r\to0$ on the unit sphere and retain the quadratic harmonic of $\widehat r$. By [the physical collinear theorem](BFSS-Collinear-Production.md#theorem-1-collinear-splitting-of-the-production-kernel), with its proof before recovery, that harmonic is exactly the insertion against the elastic threshold tensor on these inputs. It agrees with (3) divided by $L$ on the tree side. Explicitly the elastic tensor is $i c_4\mathcal M_4$, $c_4=(2/3)^{9/2}/(8(2\pi)^9)$, and the splitting harmonic is that of $-\sqrt2\tau_3\mathcal V_3/L$ with the additional $1/\sqrt3$ from the three labeled copies. Dividing their product by $2\pi i\tau_5/\sqrt6$ gives the harmonic of $\mathcal V_3\mathcal M_4/(-2L)$ since $2\tau_3 c_4/(2\pi\tau_5)=1/2$. This uses the full tensor [elastic equality](BFSS-All-Size-Amplitude.md#theorem-1-all-binary-splitting-coefficients-and-all-massless-pair-amplitudes). The real harmonic calculation is valid with every spin index. Other terms of the raw physical formula have direction-independent limits against smooth incident tests by the uniform cap estimates in [the proof of the collinear theorem](BFSS-Collinear-Production.md#2-projection-on-the-external-elastic-amplitude). Insertion against this nonzero harmonic is injective on the spectator factor. Thus $S$ annihilates the high incident inputs, as claimed. Scaling gives all equal radii, with the possible polynomial anomaly already discussed.

At this point set aside the $N_{4,A}/A$ term of (4) in the low incident remainder. Its numerator has incident degree at most two and $A=p^2+r^2$ is fixed at given final momenta. This remains true on the equal-radius shell. In the following division $S$ denotes the difference with this term omitted.

The following division is important. It is not enough to know that a general rational function is continuous at a **real** pair coincidence. Here the only polar numerator is the specified quadratic times an $r$-independent function. On $p^2=n^2$ fix generic real $p$ and continue in $n$ from the incident sphere. Since the restriction of $S$ equals a polynomial there, each of its two transfer groups has regular single-valued germ at the generic point of its own divisor. The two affine hyperplane sections in $n$ are distinct, irreducible and generically smooth as in [the incident continuation argument](BFSS-Ward-Pencil.md#corollary-4-uniqueness-after-removal-of-the-other-divisors). Monodromy eliminates the restricted logarithmic and half-power coefficients separately. For the rational part, each group has only one possible denominator, a power of its prime, so regularity removes the whole denominator on this shell. These conclusions hold in the four-point shell ring by varying $p$ over a real open set. More explicitly both transfer divisors project dominantly to $p$ with generically irreducible fibers, and any nonzero polar numerator modulo the prime would remain nonzero on generic such fibers.

It follows that modulo $p^2-n^2$ the rational part of each group is a homogeneous polynomial of degree two and all other coefficients vanish. Take a polynomial extension of each such quadratic. Multiplied by $\mathscr I(r)/L$ it contributes only to the low incident remainder. For every remaining numerator clear the power of the corresponding transfer, divide by $p^2-n^2$ in the polynomial ring, and restore the transfer factor. Since $p^2-n^2=-L$ on the five-leg shell this removes the pair denominator entirely. The logarithmic and square-root factors can simply be carried along in this division. This proves cancellation modulo the low incident remainder on the whole homogeneous shell.

## 5. The remaining terms

Subtract the tree with the multiplier of (1) from the physical kernel. Sections 2–4 leave only single transfer terms and a polynomial of degree at most three in $n$ at fixed final momenta. In particular every rational single transfer term has homogeneous degree two. We verify the line degrees for [Ward uniqueness](BFSS-Ward-Pencil.md#corollary-4-uniqueness-after-removal-of-the-other-divisors).

* For $D_i$ fix $q=p_i-n$ and vary $p_i,n$ by the same vector perpendicular to $q$, holding $r_i$ fixed. The local physical terms together have degree at most five by [the spectator degree theorem](BFSS-Production-Degree.md#theorem-1-spectator-degree-at-fixed-transfer). The single terms left from diagram or mixed-pole division have numerator degree at most four. The subtracted pair representative (4) for this transfer has the same bound along this line since $r_i$ is fixed. The quadratic polynomial removed in Section 4 also obeys the bound. Dividing out $L_i$ leaves the line degree unchanged at generic $r_i$, so the resulting coefficients have degree at most five.
* For $X_i$ use line (7) of [the crossed transfer test](BFSS-Ward-Pencil.md#proposition-3-a-crossed-transfer). The crossed physical terms have $m\ge9$ by [the kernel counts](BFSS-Production-Kernel.md#2-the-internal-and-state-terms), hence at most two momentum powers apart from the transfer function and the possible quadratic direction. Before canceling $L_i$ multiply this group by $L_i$. Including the single diagram terms and the crossed part of (4), the degree along the line is then at most six, since $X_i$ is fixed. The removed polynomial from Section 4 adds at most four degrees after insertion. After cancellation the quotient is polynomial along the line, of degree at most six as well.

All these bounds hold for the separate branch and logarithmic coefficients, with fixed transfer along the relevant lines. The **full difference** satisfies the Ward equations. Corollary 4 of the Ward calculation therefore makes it zero. In particular the unknown low incident polynomial is fixed even though it was never evaluated by a separate integral. This establishes (1) by the uniform production theorem. Nonvanishing follows, for example, from [the real circular test](BFSS-Collinear-Production.md#3-the-real-gravitational-test). $\square$

The comparison is for the leading threshold coefficient at fixed longitudinal size three. It gives neither a finite-energy equality to a tree nor a large-size or decompactification theorem. [Finite checks](checks/check_bfss_einstein_production.py) cover the kinematics, diagram incidence, gauge inverse and both normalizations.
