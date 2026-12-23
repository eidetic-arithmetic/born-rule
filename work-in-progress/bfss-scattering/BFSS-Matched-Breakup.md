# Matching the three-particle wave and the order-eighteen optical identity

Use the physical size-three BFSS problem, with the zero states and charge squares of [OpenAI, Theorem 1.1 and Proposition 2.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). Write $B$ for the block from $1+2$ to $1+1+1$, $S$ for the elastic block and $\mathcal K_3$ for the [normalized four-particle operator](BFSS-All-Size-Amplitude.md#theorem-1-all-binary-splitting-coefficients-and-all-massless-pair-amplitudes).

### Theorem 1. The elastic cut at size three

In angular operator norm as $k\downarrow0$,
$$
 \boxed{\displaystyle
        B^*B=o(k^{18}),\qquad
        \frac{S+S^*}{2}=1-\tfrac12 k^{18}\mathcal K_3^2+o(k^{18}).}
$$
Here $B$ uses energy fibers almost everywhere, and $B^*B=1-S^*S$ has the continuous representative. The theorem leaves the skew part and the first nonzero production term undetermined.

## 1. Subtract before cutting

Work in one binary chart. Use $T$ from [the ninth lift](BFSS-Ninth-Lift.md#theorem-2-simultaneous-cancellation-below-ten) and $E$ from [the nested expansion](BFSS-Nested-Wave.md#proposition-1-nested-expansion). Use the same equivariant moving section $L$ as for $T$. Write $E^d,E^x$ for the direct and crossed pieces. We first construct a correction $F$ for the direct piece. Formally reexpress $T-E^d$ as
$$
                 L\sum_{n=0}^9 U_n+(1-P_L)\sum_{j\le10} V_j,
 \tag{1}
$$
with $n$ integral and $j$ in half steps. These letters now denote **differences**. Use $V_j$ perpendicular to $L^0$ by formally inverting $1-P_L$ from that fixed complement to the moving complement (constant term identity there). Equivalently first apply $L^*$ to get the slow coefficients, then solve triangularly in the complement. Omission of a slow term at ten does not affect the charge defect through $19/2$. By construction
$$
           Q_v F-FD_v=-Z_v^{E^d}\quad\text{through weight }19/2
 \tag{2}
$$
for every label. In the physical correction use exactly (1), keeping the outer factors unexpanded.

Here and below shell estimates omit $R^{l-j}$ for $l$ derivatives at weight $j$ and include the word and direction estimates of [the inner calculus](BFSS-Three-Color-Lift.md#3-the-moving-section-and-coefficient-bounds). We claim, with $\theta_j=9.4-0.02j$,
$$
 \|U_n\|_W\le C W^{n-\theta_n},\qquad
 \|V_j\|_W\le C W^{j-3/2-\theta_j}.
 \tag{3}
$$
The fast sum starts at $j=1/2$ since the zeroth wave is on the line. We allow even early terms driven solely by the separated source.

**Preliminary bound.** For $n>0$ the slow terms satisfy $\|U_n\|_W\le C W^{n-6}$. For $T$ this is the ninth lift. For $L^*E^d$ the apparent larger $W^{n-9/2}$ coefficient vanishes. Indeed in the nested calculation rescale the near shell to one and take $h_0=W^{-3/2}$ to zero, keeping $u$ as parameter. Every positive lift index gains at least $h_0$ after counting derivatives in near units. In the ground term the near displacement and the change from linear normal projection cost $O(h_0)$ in oscillator moments. At $h_0=0$ the external product is precisely $L$ on the commuting tuple in the oblique slice, including the Jacobian. Its contraction is one for **every** small $u$, and the spectator argument is unchanged. Only the near ground times the tail remains, independent of $u$. The same error $O(h_0)$ applies to each fixed Taylor coefficient in $u$ by the smooth scaled equations of Section 2 of the nested expansion (normal cutoff tails cost arbitrary powers). This proves the preliminary bound, in particular excluding an undetermined constant at nine.

**Fast induction.** At weight $\lambda=j-1/2$ solve the complementary part of (2) by the leading fast inverse. A previous $V_i$ acted on by the internal charge loses $W^{1/2}$, matching the extra half weight. Higher Taylor terms in the leading fast multiplier trade equal weight and internal growth. The remaining terms have the bounds of items 1–2 of the inner calculus. In particular a slow $U_i$ contributes in the complement only with extra weight $p\ge1$ and growth at most $W^{p-1}$ because the free slow part is on the line. The separated inhomogeneity costs $W^{\lambda-14.5}$ by (2) of the nested expansion. These bounds imply (3) at $j$ from the previous bounds. This argument also covers a possible early fast coefficient driven solely by the inhomogeneity. Fast indices needed for the projected equation at $n$ are at most $n-1$, so there is no circular dependence.

**Slow induction.** In the projected equation at $n$ the unknown is $q_v U_n$. Apart from the separated source the largest term is
$-[D_v,U_{n-1}]$ (the bracket denotes left action minus right action). The other slow couplings of extra weight $p$ cost $W^{p-5/2}$ by item 3 of the inner calculus. A fast term enters with extra weight $p\ge1$ and growth at most $W^{p-1}$ by item 4. Thus for $n\ge1$
$$
             \|q_v U_n\|_W\le C W^{n-1-\theta_{n-1}} .
 \tag{4}
$$
At zero $U_0=\Phi-I_6^{(2)}\tau$ in the internal factor. Its charge has shell norm $O(W^{-14.5})$ and its norm is $O(W^{-6})$ by [the absolute tail](BFSS-Bound-State-Tail.md#theorem-1-absolute-tail-and-sharp-moment) and the first positive separated index. In using (4) and the fast induction, the corresponding word estimates follow from the same product counts and the inhomogeneous elliptic estimate of [Section 2 of the lift](BFSS-Three-Color-Lift.md#2-a-weighted-inverse-on-the-internal-continuum) once the undifferentiated slow estimate is proved.

## 2. Excluding the missing internal powers

Apply [the weighted asymptotic quotient, Lemma 3](BFSS-Weighted-Charge.md#lemma-3-the-asymptotic-quotient) between the preliminary exponent (slightly decreased) and $\theta_n-n$, using (4). Within an interval without roots, membership improves up to the desired weight: the two weighted solution spaces have the same kernel and cokernel there by the index and nesting, so the better solution differs only by a kernel element. More explicitly, solvability at the lower weight annihilates the adjoint kernel there, which contains the adjoint kernel at the higher weight when no jump occurs, by equality of dimensions. At zero use the improved right side just given. At every crossed root $\delta$ the leading term is a lifted free solution; the remainder has a strictly better exponent. The free coefficient is common to all labels since the scalar lift can be used in the quotient and the annular rescaled limit is unique. This argument can be made coefficient by coefficient in the spectator derivatives. The estimates are uniform for the angular parameters and their derivatives: off the roots the closed graph estimate uses the stronger equation norm and the original weaker norm, and the same argument applies after differentiation of the vanishing boundary coefficient.

The starting weight is greater than $-9/2$ even at nine. Hence only decaying free multipoles occur. At zero the singlet condition allows only degree two, already passed by the preliminary estimate. At $n>0$ a nonzero leading coefficient has the form
$$
                 P(y)=|y|^{-7-2l}P_l(y),\qquad
                 \delta=5/2+l,\qquad l\ge2 .
$$
Here $P_l$ is harmonic of degree $l$. The lower bound follows from the common null-spinor line in [the eight-label proof](BFSS-Overlap-Rigidity.md#theorem-2-rigidity-through-four-additional-inverse-powers). Since $\delta<\theta_n-n$, this leaves only $1\le n\le4$. At these orders the spectator differential order is at most $n-1$ by the ninth lift and the nested expansion. Indeed further Taylor terms from $L^*$ cost positive weight and no spectator order.

We justify use of the **successor** without assuming an expansion for it. The projected equation at $n+1$ gives
$$
        q_v U_{n+1}=-[D_v,U_n]+O_W(W^{-\delta-\epsilon})
 \tag{5}
$$
for some $\epsilon>0$. The nonfree terms here use earlier slow indices and fast indices through $n$, already estimated from earlier slow indices. Their counts above gain $3/2$ over the free term at the target exponent. Let $I=I_6^{(2)}$ act on internal free tests, and $g=I^* U_{n+1}$ distributionally on the exterior. For tests dilated unitarily to a shell $W$ the error in commuting $d_v$, the free internal charge, past $I^*$ is bounded by $C W^{-10} W^{n+1-6}$ by the separated defect and the preliminary norm. The constant uses a fixed finite number of smooth seminorms of the undilated test. Likewise $I^*U_n=P$ modulo an error $O(W^{-\delta-\epsilon})$ in these tests, by the quotient with scalar lift and the $O(W^{-3/2})$ annular lift difference. Thus (5) holds for $d_v g$ with $P$ on the right in this weak sense. This estimates all angular tests and radial derivatives in distribution sense, with a derivative costing $W^{-1}$ on the rescaled annulus.

For precision, write $\beta=-6-l$ and apply $d_v$ again. Since $d_v P=0$ and the two free factors anticommute, $\Delta g$ has only the improved error, of ordinary homogeneous degree at most $\beta-2-\epsilon$ in scaled distributions. On each spherical harmonic of degree $j$, Mellin transform a cutoff of $g$ at infinity using $r^{-z}dr/r$. Initially take $\Re z$ large by the preliminary bound. Multiplication by
$$
                        z(z+7)-j(j+7)
$$
gives the transform of $r^2\Delta g$ up to entire compact terms. The latter transform is holomorphic for $\Re z>\beta-\epsilon$ by the shell estimate and dyadic summation with derivatives of the Mellin test. Hence at $\beta$ there is at most a simple pole, only on degree $l-1$. Its residue defines a homogeneous harmonic $P'$ of degree $\beta$, allowing zero. Taking residues of the first-order equations at $\beta-1$ gives
$$
                    d_v P'=-[D_v,P]
$$
simultaneously. This last operation uses only finitely many harmonics per test since the first-order angular operators shift degrees by at most one. No assertion about poles farther right is required. The [eight-label argument](BFSS-Overlap-Rigidity.md#lemma-1-an-intertwiner-for-eight-labels) now forces $P=0$: clear the radial factor, set $y=z$ null and take $v\in\ker\gamma(z)$, obtaining $D_vP_l(z)=P_l(z)D_v$. This contradiction at each putative root proves (3).

## 3. The crossed terms

For these terms only one fixed testing charge is needed. Both $E^x$ and $Z^{E^x}$ start at nine. Thus the leading wave is on the fast line (look at weight $17/2$), and
$$
               (L^0)^* Z^{E^x}_{v,9}=q_v (L^0)^* E^x_9 .
$$
This coefficient acts on $f(-c/2)$ and is orthogonal to $\Phi$. Indeed cutting the right side off at internal radius $W$ and transferring the derivative costs $C W^{-1} W^{-9/2} W^{9/2}$ on the transition, tending to zero. The left side has shell size $O(W^{-11/2})$. Solve for a crossed slow correction at nine with the negative of this left side as source, by [weighted inversion](BFSS-Weighted-Charge.md#theorem-1-exact-exterior-bound-fredholm-criterion-and-index) at exponent one. It satisfies (3). At nine and $19/2$ remove the complementary errors by the single fixed fast inverse in (1), adding terms at $19/2$ and ten. The half-integral projected equation vanishes by outer normal parity. The very same fast counts apply, now with right compositions acting at the indicated shifted argument. Thus (2) through $19/2$ and (3) hold for this correction and its own source for the chosen label. Use $F$ henceforth for the sum of both corrections.

## 4. A single physical test

Use $E+\zeta F$ in the physical space, with $\zeta$ the binary tube cutoff as in [the original lift](BFSS-Three-Color-Lift.md#7-the-physical-cutoff-and-its-source), including outer normal and bounded radial cutoffs, and the chart understood modulo permutations. Choose the opening of the separated normal cutoff sufficiently small. On separated support with minimum distance much smaller than the largest, the nested chart then has outer normal inside its plateau by Section 2 of the nested expansion. The other portion of separated support has all distances comparable. Set $f=\Gamma_k^* b$ for an incoming unit angular test of ordinary degrees at least three. On dyadic physical radius $R$ put $s=kR$ and
$$
 A(s)=\begin{cases}
 s^{15/2},&s\le1,\\
 s^{17/2},&s>1.
 \end{cases}
$$
The annular norm of $R^l\partial^l f$ through $l=8$ on balls of radius $C R$ is at most $C k^{-1} A(s)$ by [the spherical wave estimates](BFSS-On-Shell.md#2-bounds-on-spherical-waves-and-the-source), including Taylor orthogonality at zero. Fixed rescalings and the shifts of (3) in the nested expansion are allowed.

The charge source of the combined wave on a binary shell has norm
$$
                \le C k^{-1} A(s) R^{-10} W^{-1/5}.
 \tag{6}
$$
Here are the counts.

* On the plateau, expand the defect of $E$ by [Proposition 1](BFSS-Nested-Wave.md#proposition-1-nested-expansion). In $Q_v F-F D_v$ keep the moving factors until using the Taylor remainder bounds of [the inner calculus](BFSS-Three-Color-Lift.md#6-one-physical-dilation-and-the-unexpanded-residual). Through $19/2$ there is exact cancellation. At $\lambda\ge10$ the full residual coefficients on $F$ cost at most $R^{l-\lambda}W^{\lambda-1-9.2}$. For the slow internal charge use (4) and the crossed equation, and for a fast coefficient use (3) including the $W^{1/2}$ cost of an internal derivative. All higher powers are accompanied by matching ratios $W/R$. This applies to Taylor remainders by the same smooth coefficient bounds, including the rank-one cancellation for $E_v L$ in the notation of the inner calculus. The separated remainder in Proposition 1 of the nested expansion has the stronger $W^{-9/2}$.
* At $W\asymp R$ differentiate the cutoff at cost $R^{-1}$ on (3), giving $R^{-10.2}$ after removing $R^l$. On this transition use the plateau estimate times the cutoff plus the remaining fraction of the separated defect. With comparable distances the separated defect costs $R^{-10-9/2}$ by minimum-distance decay and the tail integrated in its own nine-vector. This last estimate also covers the entire separated region away from binary charts, using the ball estimate in the spectator even when that spectator coordinate is small. Outer normal tails of $F$ cost arbitrary powers by oscillator moments. Bounded shells use smooth cutoffs.
* For the derivative budget the separated wave through ten has order at most six by the shift count (three original derivatives plus at most three shifts), and its defect remainder uses at most eight. For the inner wave the slow order is at most seven. The fast order through index ten is also at most seven. To detail the last improvement over the coarse floor estimate, before conjugation a free new derivative on a fast term needs an index increment $3/2$, so its predecessor through $17/2$ has order at most seven and in fact at most six: through index seven the floor bound is five, and from seven through $17/2$ at most one derivative can be added. Terms on slow inputs adding a derivative require increment three, with slow order at most $i-3$ at $i\ge3$. Right effective terms of weight $i$ add at most $i-3$ orders with increment $i+1/2$. Terms with no new derivative do not increase the maximum. Right conjugations add at most $p-2$ orders for weight $p\ge2$, preserving the improved bound. Thus a final charge uses at most eight.


For use in [the stationary identity](BFSS-Breakup-Bound.md#1-a-charge-source-modulo-changes-of-comparison-wave), the difference of sources has one physical position moment for fixed $k$ by (6) and the old bounds. For the **waves** it suffices that the norm of their difference on an escaping shell tends to zero. Indeed truncate the difference at radius $L$ in the charge identity there. The cutoff derivative costs $C/L$, canceled by the position weight of the transform on that shell. Compact graph approximation applies before removing this truncation.

Here are the fixed-$k$ details, since derivatives now cost constants, not inverse radii. Each fixed derivative of the spectator has norm $O_k(R^{1/2})$ on the ball. With all distances comparable the separated wave therefore costs $O_k(R^{1/2-9/2})$ using the tail. Throughout the binary tube the crossed separated term costs the same after summing $W$, since its tail costs $R^{-9}$, the near volume square root $W^{9/2}$, and derivative coefficients are bounded. The crossed spectator map has uniformly invertible differential in $c$ there. The crossed corrections obey (3) with no spectator derivatives through the indices used.

On $W\ge R^{1/4}$ the direct separated term costs $O_k(R^{1/2}W^{-9/2})$ per shell by the unexpanded lift. The original binary term tends to zero there by its coefficient estimates. For (1), every positive integer slow weight $n$ has order at most $n-1$ since the only possible order $n$ in the separated expansion would differentiate the spectator in the isolated cluster limit. Fast coefficients have order at most $j-1/2$ by the same reasoning for integer $j$ and the Taylor count for half weights. Thus (3) gives decay after the $R^{1/2}$ wave cost, even at equality in the fast count since $j-3/2-\theta_j\le-0.7$. At zero use (3) directly.

For $W<R^{1/4}$ expand the direct separated wave through weight ten. The remainder at $21/2$ costs at most $C_k R^{1/2+7-21/2}W^{21/2-9/2}$ by the proof of the nested expansion with at most four extra shift derivatives. This tends to zero after summation. Recombining with (1) recovers the ninth lift except for the omitted slow term at ten and Taylor remainders in the moving factors. The slow term has order at most six and growth at most $W^{10-9/2}$. For the moving remainders from index $j$ in (1) the estimate is $C_k R^{1/2+l-j} W^{j-\theta_j}(W/R)^p$ with $p\ge1$ and $j+p>10$ for fast terms, $j+p\ge10$ for slow terms. These too tend to zero. The ninth lift and the original one both have leading $L^0\Phi$ with remainder tending to zero on these shells: the moving section change costs $O(W/R)$, the remaining inner terms use the orders in Theorem 2 of the ninth lift and growth $W^{j-6}$, with $j\le10$. For instance the largest fast growth $W^4$ at ten is multiplied by at most $R^{-2}$ before the wave cost. The original lift has the same bounds here by the sharpened shell calculation of [the previous breakup estimate](BFSS-Breakup-Bound.md#theorem-3-a-rate-independent-of-the-threshold-transform-power), or directly by its weaker indices through five. All omitted normal tails are rapidly decreasing. This proves the change of test is legitimate.

## 5. Taking the triple output

Use incoming degrees at least four so that both sources in the stationary identity have inputs of degrees at least three. By [the spatial transform estimates (2)](BFSS-Threshold-Transform.md#theorem-1-norm-comparison-on-all-open-channels), use $s^3$ when $s\le1$ and $s$ otherwise. After division by $k^9$, (6) then has summable majorant
$$
               C W^{-1/5}\min(s^{1/2},s^{-1/2}).
$$
The comparable separated region has an extra $R^{-9/2}$ relative to the same radial estimate. For the binary terms retain first only $W$ bounded and $s$ bounded above and away from zero. The triple output of $kT_+$ tends to zero uniformly on normalized sources here. Indeed [the narrow-support proof](BFSS-Breakup-Bound.md#theorem-2-an-exponent-from-the-threshold-transform) gives the transform comparison error $O(k^\gamma)$ and free restriction bound $O((kW)^{9/2})$ when the outer physical normal length is at most $W$. The discarded part of the source is negligible even after the normalization in (6) by outer oscillator moments. All estimates used in (6) allow these moments, by the scaled slice bounds. Thus the triple block on these inputs is $o(k^9)$ by removing the two summable tails. In fact the same majorant gives a positive power improvement by the argument below.

Apply [the exact two-trace recovery](BFSS-Breakup-Bound.md#4-recovering-the-omitted-degrees) to $B^*B$. Its high compression is $o(k^{18})$ and the omitted zonal polynomials have degree at most three. Hence the full norm is $o(k^{18})$. Now
$$
           2-S-S^*=(S-1)^*(S-1)+B^*B .
$$
Insert $S-1=i k^9\mathcal K_3+o(k^9)$ and use continuity of the elastic representative. This proves Theorem 1. $\square$

### Corollary 2. A power beyond eighteen

For $\gamma$ in the threshold transform estimate one can take
$$
               \|B(k)\|=O(k^{9+\min(1/10,\gamma/6)}).
$$
Indeed discard $R<k^{-1/2}$ and $W>k^{-1/2}$ by the preceding majorant at costs $O(k^{1/4})$ and $O(k^{1/10})$ after normalization. Comparable separated terms on the remaining shells are negligible. Discard outer normal lengths greater than $W$ by moments. In the remaining comparison divide the free and error estimates by the spatial factor already used. For $s\ge1$ this gives at most $C(k^\gamma+k^{9/4})$ since the error costs $k^\gamma(1+s)$. For $s<1$ use the better of one and $C(k^\gamma+k^{9/4})s^{-3}$. Summing against $s^{1/2}$ costs $O((k^\gamma+k^{9/4})^{1/6})$. The two-trace recovery preserves this amplitude gain by squaring and taking square roots.
