# An exterior charge lift for a singleton scattering from the two-color bound state

At size three an external particle already has a power-law tail into a different channel. Two issues occur together. The internal zero eigenvalue lies at the bottom of a continuum, so an inverse on its complement has no spectral gap. And expanding the external oscillator at scalar block centers alone fails when the internal matrices grow proportionally to the separation. We retain an exact moving oscillator section, and use a weighted inverse for the internal equation.

## 1. Coordinates and conclusion

Use the physical relative three-color Hamiltonian and charges, the partition $1+2$, and [the perpendicular slice](BFSS-Unequal-Separations.md#2-a-uniform-perpendicular-slice) with
$$
c=\sqrt{2/3}(x_1-x_{23}),\quad R=|c|,\quad
 Y\in\mathbb R^{3\times9},\quad w=(1+|Y|^2)^{1/2}.
$$
Here $x_1,x_{23}$ are the singleton and two-color trace positions, $Y$ is the trace-orthonormal relative tuple inside the second block, and $z$ is the external off-block normal. Use flat density, normal variable $t=\sqrt R\,z$ with the unitary fiber normalization, and $w\le\epsilon R,\ |z|\le\epsilon R$ for sufficiently small fixed $\epsilon$. Work on the physical slice with residual block equivariance. Let $\Phi$ be the unit internal zero state from [OpenAI, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf) at size two. The free center and internal charges are $D_v=\theta(\gamma(p_c)v)$ and $q_v$, respectively, with the graded convention. Write $Q_v$ for the full charge.

Fix one unit real spinor $v_0$, and take $L$ to be the [exact fast kernel section](BFSS-Unequal-Separations.md#4-the-fast-line-uniformly-over-all-shapes) for this spinor at $(c,Y)$. It acts as an even map on slow spinors. Denote $P_L=LL^*$ in the fast fiber. Use center weights as in [the two-body calculation](BFSS-Exterior-Charges.md#1-what-the-theorem-controls): a term of weight $j$ at order $d$ in $p_c$ has coefficient $R^{d-j}$ times a function of direction and spectator variables. In taking homogeneous expansions the spectator variables $Y,t$ are fixed. The exact $L$ depends on $c/R,Y/R$ and $t$. It is kept unexpanded in the final lift.

### Theorem 1. Cancellation through weight five

There is a finite differential lift of center order at most **two**, of the form
$$
T=L\left(\Phi+\sum_{j=2}^5 U_j\right)
          +(1-P_L)\sum_{j=3/2,\,2,\,5/2,\ldots,6} V_j .
\tag{1}
$$
The $U_j$ have values in the internal space and the $V_j$ also use the external oscillator. The subscript is the center weight, and every term with $j\le4$ has order at most one. All coefficients are smooth in direction. For **every** real spinor $v$ the expansion of
$$
Z_v^\circ=Q_v T-T D_v
\tag{2}
$$
has no term of weight less than six. This is an identity of the coefficient functions of $Y,t$. The construction uses the fixed section for $v_0$ even when testing other spinors. It is covariant under simultaneous rotations of the data and $v_0$.

Here are bounds for the internal coefficients in (1). Factor out the indicated center powers. On $w\asymp W\ge1$ the norm, integrated in $Y$ and also in $t$ when present, has the bounds
$$
\begin{array}{c|c}
\text{coefficient} &\text{shell norm}\\ \hline
\Phi & C W^{-9/2}\\
U_j & C W^{-9/2+j-\delta_j}\\
V_j & C W^{-9/2+j-3/2}
\end{array}
\qquad
(\delta_2,\delta_3,\delta_4,\delta_5)=(1,\,19/20,\,4/5,\,13/20).
\tag{3}
$$
For $V_j$ of positive center order the bound gains at least $W^{-1/2}$. The estimates include any fixed finite number of direction derivatives, oscillator words in $t,\partial_t$, and internal words of length $l$ in $\partial_Y,[Y,Y]$ at the additional cost $C_l W^{l/2}$. The notation $[Y,Y]$ denotes any component of an internal commutator. We prove below also the estimates for the unexpanded remainder and for the pairing of the lift with (2).

## 2. A weighted inverse on the internal continuum

For bookkeeping write $f\in\mathcal B_b$ when it has the shell and word bounds in (3) with exponent $-9/2+b$. This convention applies to matrix-valued coefficients and smooth finite parameter families with their derivatives on compact sets. Thus $\Phi\in\mathcal B_0$ by [the absolute tail law](BFSS-Bound-State-Tail.md#theorem-1-absolute-tail-and-sharp-moment) and [the scaled elliptic estimate (14)](BFSS-Unequal-Separations.md#8-internal-regularity-and-cutoffs).

Suppose $q=q_v$ for unit $v$, $P_\Phi$ projects onto the internal zero space with its external slow spin multiplicity, $P_\Phi f=0$, and $w f\in L^2$. Then $q u=f$ has a unique solution $u\perp\operatorname{ran}P_\Phi$ in $D(q)$. Indeed by [the dual Hardy estimate](BFSS-Point-Gap.md#2-a-dual-hardy-estimate)
$$
|\langle f,h\rangle|\le C\|w f\|\,\|q h\|
$$
for $h\in D(q)$. Represent this functional on the closure of the range and use self-adjointness. Moreover
$$
\|w^\alpha u\|\le C_\alpha\|w^{\alpha+1} f\|,\qquad 0\le\alpha<5/2 .
\tag{4}
$$
To prove this apply [the exterior Hardy constant $49/8$](BFSS-Infrared-Spectrum.md#theorem-2-exact-exterior-hardy-constant) to $u$ times an exterior cutoff and $\min(|Y|^{\alpha+1},M)$. The derivative of this factor costs at most $(\alpha+1)/\sqrt2$ times the same factor divided by $|Y|$ by the Clifford product rule. This is strictly below the square root of an admissible exterior constant. Absorb it and bound the inner transition by the unweighted estimate. Remove the cap by monotone convergence, using large compact cutoffs first for fixed $M$.

If $f\in\mathcal B_b$ and $b<7/2-\alpha$, (4) gives the shell bound $u\in\mathcal B_{9/2-\alpha}$, including the word estimates. For the latter use $q^2 u=q f$ on each enlarged shell. Divide the internal square by $W$ and write the positive kinetic and bracket terms as squares of the words of length one scaled by $W^{-1/2}$. The linear fermion term divided by $W$ is bounded. Commutators of scaled letters and their iterated derivatives are bounded there. The source $q f/W$ and its scaled words are bounded in norm by $C_l W^{-1/2}\|f\|_{\mathcal B_b,l+1}W^{-9/2+b}$, where the seminorm uses the bounds through length $l+1$. Testing the differentiated equation against the same word on $u$ with a nested cutoff gives the next scaled derivative and bracket norms: in each commutator of a square with a word move one remaining letter to the test or estimate the first-order term by Cauchy–Schwarz and absorb. This is the [inhomogeneous version of the shell estimate](BFSS-Unequal-Separations.md#8-internal-regularity-and-cutoffs); the source bound is smaller than $C_l W^{-\alpha}$. Local regularity follows from the elliptic equation on the full internal tuple by compact gauge averaging of tests. Parameter derivatives use the same fixed inverse and estimates. No gap at zero in the internal Hamiltonian is used.

## 3. The moving section and coefficient bounds

We record the relevant powers from the [symmetric charge formula (3)–(4)](BFSS-Unequal-Separations.md#3-a-symmetric-expression-for-the-charge). Normal reflection means reflection of $t$ alone. In local frames,
$$
Q_v=E_v+q_v+D_v^H+\mathcal V_v ,
\qquad E_v=\sqrt R\,e_v(c/R,Y/R).
\tag{5}
$$
Here $D_v^H$ uses horizontal center derivatives and the scaled normal dilation. The internal derivatives use fixed $t$. We write $e_v^0=e_v(c/R,0)$, $L^0=L(c/R,0)$, $P^0=L^0(L^0)^*$. On the neutral fast fiber $(e_v^0)^2=|v|^2\mathcal N$ for a common oscillator number operator with gap on $1-P^0$ by [OpenAI §4.2, (4.11)–(4.12)](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). The fast charge is odd in the normal variable and has only fast Clifford generators with the slow grading. The exact $L$ is even under both fast grading and normal reflection. The section and its fixed derivatives in the displayed dimensionless parameters are bounded in any needed oscillator norms. This follows by the contour and graph estimates in [the fast-line construction](BFSS-Unequal-Separations.md#4-the-fast-line-uniformly-over-all-shapes). One can use any fixed finite number of norms in the calculations, shrinking the tube for that finite list. At $Y/R=0$ the Taylor coefficients to every fixed order are finite oscillator polynomials by the reduced oscillator inverse or the differentiated projection formula.

The following counts apply after normal derivatives have been counted as oscillator letters and after moving slow derivatives to the right.

1. In $\mathcal V_v$ the terms without slow derivatives have the form $R^{-1}$ times smooth functions of $Y/R$ and series in $R^{-3/2}$ starting at degree zero. The coefficient of a slow derivative starts at $R^{-3/2}$, with the same subsequent steps. The first sequence has normal parity $(-1)^j$ at step $j$ starting with $j=0$; the second has parity $(-1)^{j+1}$. Normal polynomial and derivative factors are included in the parity. Equivalently the sign at weight $\lambda$ in the entire charge is $(-1)^{2\lambda}$. These statements follow by expanding the inverse flag matrix in $z/R$ at fixed $Y/R$. A slow derivative coefficient uses $[w_\xi,z]$ with flag velocity $O(R^{-1})$ and one normal variable, whereas the vertical velocity has a normal derivative of size $\sqrt R$ and its constant part is included in $E_v$. Differentiations in symmetrizing a slow term cost $R^{-1}$ on the smooth coefficients. The $R^{-1}$ part without slow derivatives includes the quadratic normal multiplier and the leading orbit term.
2. On the section, $L^*E_v L=0$, by parity. More strongly the Taylor coefficients of $E_v L$ of weight $\lambda$ vanish below $3/2$ and, applied to an input in $\mathcal B_b$, have class $\mathcal B_{b+\lambda-1}$. Indeed, on every commuting $Y$ the section agrees with the neutral product ground state for **all** $v$, by [diagonalization in the oblique slice](BFSS-Unequal-Separations.md#6-compression-on-the-internally-commuting-locus). For two colors this means every matrix $Y$ of rank at most one. A smooth function $F(Y/R)$ vanishing there has zero constant and linear Taylor terms. A homogeneous Taylor term of degree $m\ge2$, before its factor $R^{-m}$, is bounded by
   $$
   C W^{m-2}|[Y,Y]| .
   \tag{6}
   $$
   In fact at $|Y|\asymp W$ the distance to rank one is at most $C|[Y,Y]|/W$ by the singular values and the sum of squared two-row minors. Apply the mean value bound. The same estimate holds for a Taylor remainder starting at degree $m$, with its factor $R^{-m}$, since the subtracted Taylor terms also vanish on every rank-one ray. Derivatives of positive order $l$ have the ordinary bound $C_l W^{m-l}$ before the factor, which is at most $C_l W^{m-3/2+l/2}$ for $l\ge1$. This proves a gain of $3/2$ in the $\mathcal B$ index, including scaled words. Bounded shells use smoothness. With the prefactor $\sqrt R$ this gives the stated class.
3. For a slow input $U$ put $D_s=q_v+D_v$. Then
   $$
   L^* Q_v L U=D_s U+K_v U .
   \tag{7}
   $$
   The term of weight one before expanding in $Y/R$ in the zeroth-order defect vanishes on commuting $Y$ by [the diagonal compression calculation](BFSS-Unequal-Separations.md#6-compression-on-the-internally-commuting-locus), valid for each testing spinor since the sections coincide there. For the section derivative in directions off the commuting locus use the Berry covector of $L$ itself, which vanishes on that locus by residual torus equivariance and the parallel phase. By (6), the zeroth-order coefficient therefore begins at weight three and has class change at most $\lambda-5/2$ at weight $\lambda$. Higher normal corrections survive only with even parity, so start at $R^{-4}$. The slow derivative coefficients between the sections start at $R^{-3}$ by reflection. An internal derivative adds $1/2$ to the class, a center derivative adds one to the weight and no internal loss. Thus the same class bound holds for $K_v$ with all derivatives included. Its terms have integer weights $\lambda\ge3$ and center order $\le\lambda-3$.
4. On a complementary section $V^\perp=(1-P_L)V$, the map $L^* Q_v V^\perp$ uses $(E_v L)^*$, a derivative of the section at cost $R^{-1}$, and $\mathcal V_v$ on $V^\perp$. The free slow derivatives of $L^* V^\perp=0$ produce only a section derivative. In particular if $V$ has weight $j$ and class $\mathcal B_{j-3/2}$, the output at weight $\lambda$ is in $\mathcal B_{\lambda-5/2}$: the fast contraction in item 2 costs an additional weight at least $3/2$ with class increment at most that weight minus one, the derivative of the section costs one weight, and the general $R^{-3/2}$ derivative coefficient in item 1 can cost $1/2$ internally.

All counts use $p_c$ with weight one whether it differentiates an input or a preceding coefficient. Center derivatives of direction tensors or of the dimensionless arguments cost one power of $R^{-1}$. Taylor factors of degree $m$ in $Y/R$ add $m$ to both weight and possible class growth. Normal expansions on the tube have remainders of the same bounds as the first omitted step with polynomial losses in $t$, by the smooth inverse formula on a smaller tube. One can extend their coefficients with the even normal cutoff of [the slice estimates](BFSS-Unequal-Separations.md#5-bounds-for-the-remaining-coefficients) when evaluating full-fiber projections. The resulting errors on section moments decrease faster than any prescribed finite power of $R$.

## 4. Formal recursion with two different complementary spaces

First work without $U_2$ and include an unknown effective charge
$$
A_v=D_v+\sum_{j=3}^5 a_{v,j}
$$
on the center. We solve $Q_v T-T A_v=0$ through weight $11/2$. At the end we will remove the $a_{v,j}$ jointly. The leading lift is $L\Phi$ and has expansion starting with $L^0\Phi$.

Suppose all residual coefficients of weight less than $\lambda$ have been killed, starting with $\lambda=1$. Indeed the only earlier possible terms on $L\Phi$ vanish by item 2 of Section 3 and $q_v\Phi=0$. Write $r_{v,\lambda}$ for the first remaining coefficient. All weights run in steps of $1/2$. The following compatibility identity holds exactly as a formal differential identity:
$$
Q_v^2 T=T A_v^2+Q_v (Q_v T-T A_v)+(Q_v T-T A_v)A_v .
\tag{8}
$$
It follows from the physical square identity in [OpenAI Proposition 2.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf) that the left side is independent of the unit spinor. The coefficient identities are local on equivariant tests in the slice and hence hold throughout the Taylor expansions. Only finite oscillator polynomials and smooth internal functions are used at any fixed order.

**Fast complement.** In (8) the first possible residual term is at $\lambda-1/2$. The effective squares agree through all lower weights, since the leading lift is injective. Projecting the comparison of (8) at $\lambda-1/2$ onto $1-P^0$ shows that $e_v^0 r_{v,\lambda}$ is the same for all unit $v$, with center powers suppressed. Choose the new coefficient
$$
V_{\lambda+1/2}=-\mathcal N^{-1}_{\perp}e_v^0 r_{v,\lambda}
\tag{9}
$$
in the fast complement at $Y/R=0$, restoring the homogeneous power for that weight. It is included as $(1-P_L)V_{\lambda+1/2}$ in (1). Equation (9) kills the entire complementary defect for all $v$, since $(e_v^0)^2=\mathcal N$ and $e_v^0$ commutes with its square. This step preserves residual gauge covariance. The remaining coefficient has the form $L^0 b_{v,\lambda}$. Its normal parity is $(-1)^{2\lambda}$ by induction, so it vanishes for half-odd-integer $\lambda$. At integer $\lambda$, the projection can equivalently be computed as the coefficient of $L^*(Q_v T-T A_v)$ because all earlier orders are zero.

**Internal complement.** Items 3–4 of Section 3 and the bounds below give $b_{v,\lambda}=0$ at one and two. For $\lambda=3,4,5$, use (8) at weight $\lambda$ after (9). The effective squares already agree below that weight since $e_v^0 L^0=0$. Projecting by $(L^0)^*$ kills the unknown next fast defect and gives that
$$
(1-P_\Phi)q_v b_{v,\lambda}
$$
is independent of the unit spinor. Indeed the only weight-zero term in $Q_v$ is $q_v$, and $A_v$ starts at one. Put
$$
a_{v,\lambda}=\Phi^* b_{v,\lambda},\qquad
U_\lambda=-q_{v_0}^{-1}(1-P_\Phi)b_{v_0,\lambda}.
\tag{10}
$$
The inverse in this formula is exactly (4), justified below. The newly added $L U_\lambda$ has no earlier residual because $E_vL$ starts at weight $3/2$. It cancels the complementary part simultaneously. To check this even when a separate first derivative of $b_{v,\lambda}$ might lack a global norm, note that
$$
q_v\big(q_v U_\lambda+(1-P_\Phi)b_{v,\lambda}\big)=0
$$
distributionally, by the common internal square and the compatibility just proved. The expression in parentheses is in $L^2$ by the charge norm identity and is orthogonal to the kernel. The maximal domain assertion of OpenAI Lemma 2.3 forces it to be zero. The $P_\Phi$ comparison in (8) is legitimate also in this distributional version: apply compact internal cutoffs, and move $q_v$ to the zero state, with a derivative-of-cutoff error tending to zero. After including $a_{v,\lambda}$ the entire residual at that weight vanishes.

**Verification of the class bounds.** We detail the induction because the cutoff region $w$ proportional to $R$ is used later. For coefficients of center derivatives a right composition by a weight-$m$ center operator adds its weight and does not increase internal growth.

* The residual of $L\Phi$ at weight $\lambda$ lies in $\mathcal B_{\lambda-1}$ by items 1–2 and the section derivative. A positive center derivative gains at least $1/2$ in this index: the free center derivative cancels and the other derivative coefficients start at $R^{-3/2}$ before $p_c$. On $L U_i$ use the exact splitting $Q_v L U_i=L(q_v+D_v)U_i+(Q_v L-L D_s)U_i$. The $q_v U_i$ term has the already solved bound from (10), and all additional terms have the same count as on $L\Phi$ with input growth $i-\delta_i$ and added weight $i$. For $D_v U_i-U_iD_v$ the weight increases by one and the class is unchanged. These contributions all satisfy the positive-order gain when relevant.
* On $(1-P_L)V_j$, the leading fast term has weight shift $-1/2$ and no growth, and its subsequent Taylor terms increase the growth and weight equally. The internal charge costs $1/2$ in growth at unchanged weight. These give class $\mathcal B_{\lambda-1}$, preserving the positive-order gain. A new center derivative from the free charge increases weight by one without internal loss; the other terms have the bounds of item 1. Thus (9) gives the asserted bound for $V_{\lambda+1/2}$, including positive derivative orders.
* In the projected equation the contributions to $b_{v,\lambda}$ from $L\Phi$ and from the fast corrections are in $\mathcal B_{\lambda-5/2}$ by items 3–4. From the earlier $L U_i$ the largest possible growth is $\lambda-1-\delta_i$ from $D_v U_i-U_i D_v$. In using (7) the term $q_v U_i$ itself occurs only at weight $i$. Contributions from earlier effective coefficients have at least three more units of weight. Thus at $\lambda=3$ the class index is at most $\lambda-5/2$, and at four and five at most $\lambda-1-\delta_{\lambda-1}$. These are strictly below $7/2-\alpha_\lambda$ with $\alpha_\lambda=9/2+\delta_\lambda-\lambda$ in $(0,5/2)$. In particular the internal moments and (4) needed in (10) hold. Subtracting $P_\Phi b$ preserves these bounds. Applying Section 2 gives $U_\lambda\in\mathcal B_{\lambda-\delta_\lambda}$. This proves the induction, including the derivatives, since the fixed inverse can be used for every direction derivative. The common square comparison with $q_v b_{v,\lambda}$ above can also use these estimates directly.

**Order count.** Before eliminating the effective terms,
$$
\operatorname{ord}U_i,\ \operatorname{ord}a_{v,i}\le i-3,\qquad
\operatorname{ord} V_j\le \left\lfloor(2j-3)/3\right\rfloor .
\tag{11}
$$
For clarity the last count through $j=6$ gives respectively $0,0,0,1,1,1,2,2,2,3$. The fast correction of a defect from $L\Phi$ begins at $3/2$ for order zero and at three for order one. An additional derivative from $D_v$ on a fast correction costs at least $3/2$ in its next lift index, by (9). Applying $q_v$ adds $1/2$ to that index and no derivative. Higher terms in $E_v$ add at least one. On $L U_i$, the leading $q_v$ and free center terms take values in $L$, so they have no complementary part when computing the first uncanceled order by $1-P_L$. The remainder uses the same increments as on $L\Phi$. Terms involving the right $a_{v,i}$ respect (11) through the stated indices. In the projected equation $K_v$ has the bound in item 3. A fast correction contributes with at least one extra unit of weight, and for an extra center derivative at least $5/2$ by item 4. Thus through weight five the projected orders at $3,4,5$ are at most $0,1,2$, respectively. One can check the first integer weight three directly: $V_2$ and $V_{3/2}$ have order zero and no other fast coefficient can enter it. The projected free terms on $U_i$ increase order by at most one at the next weight. This gives (11).

## 5. Removing the slow charge defects and the third derivative

Equation (8) gives equality of the effective squares through weight six. Through weight five this follows already because the residual starts at six. At weight six project by $\Phi^*(L^0)^*$: the fast leading multiplier on the next residual gives zero, and $q_v$ on the weight-six residual pairs to zero with $\Phi$. In this step a growing weight-six coefficient causes no boundary term, by its $\mathcal B_5$ bound and the $\mathcal B_0$ bound for $\Phi$ on dyadic shells. Weight $11/2$ on the effective side is absent. All these statements compare arbitrary real unit spinors.

At the first remaining $j$ among $3,4,5$ the coefficient of weight $j+1$ in $A_v^2$ is therefore independent of $v$ for unit $v$ and equals $M=\{D_v,a_{v,j}\}$. It has order at most $j-2$, and
$$
[D_v,M]+[a_{v,j},h]=0,\qquad h=p_c^2/2 .
$$
Use [the polynomial division proof](BFSS-Exterior-Charges.md#4-a-polynomial-test-on-the-energy-shell) with weight $m=j+1\in\{4,5,6\}$. To specify its application here, at all these weights $m+1<9$, so there is no contact term. The on-shell kernel must be a scalar multiple of the eight-plane spin lift and has polynomial degree less than eight in the mean momentum. It therefore vanishes. Division by the free energy difference gives
$$
M=[h,B_{j-1}],\qquad \operatorname{ord} B_{j-1}\le j-3 ,
$$
since $m-2-(j-3)>0$. Formal self-adjointness was needed only to choose a skew-adjoint quotient in the earlier lemma. Here use the quotient directly. Then $a_{v,j}-[D_v,B_{j-1}]$ anticommutes with $D_v$, hence commutes with $h$. It is zero. Indeed its coefficients have positive decay powers less than nine and its commutator with $h$ of weight $j+2<9$ extends through the origin. Fourier transformation gives a polynomial in mean momentum killed by the free energy difference off zero transfer, hence zero there. No nonzero polynomial in position can have this decay.

Multiply $T$ on the right by $1-B_{j-1}$ and conjugate $A_v$ accordingly with the formal inverse on the left. This removes the entire charge term at $j$. Iterate in increasing $j$. The weight-five change induced by the first transformation involves only $a_{v,3}$ and $B_2$ and their commutator-level expression $[D_v,B_2]=a_{v,3}$, so the required order bound at five persists. The transformations preserve equality of the effective squares to the required order. Keep only the terms $U_j,V_j$ through the upper limits in (1), retaining $L$ and $1-P_L$ exactly. Omitted slow lifts of index at least six cannot affect a weight below six since $E_v L$ starts at $3/2$. Omitted fast lifts start at $13/2$. The new $U_2$ is a multiple of $\Phi$ of center order zero. The class bounds (3) persist since a positive weight added on the right by $B_i$ costs no internal growth. The order bounds (11) for $j\ge3$ and the fast terms still hold, by their finite ranges. We have proved the vanishing asserted in (2).

There is one potential third-order coefficient, in $V_6$. Use now the **physical Hamiltonian**. From the residual count,
$$
H T-T h=0\qquad\text{through weight five}.
\tag{12}
$$
In the center derivative expansion of $H$ the double derivative is the free scalar principal part plus terms of weight at least five. Indeed the center velocity in the [slice differential (2)](BFSS-Unequal-Separations.md#2-a-uniform-perpendicular-slice) is the free center projection plus a term $O(|z|/R)$ on off-block variations and $O(|z|^2/R^2)$ on center variations. There is no change on traceless internal variations. Squaring these velocities to form the center metric gives a correction starting at $R^{-3}$ in scaled moments. A single center derivative term in $H$ starts at weight two. To see the latter also from (5), a free $D_v$ derivative cancels against $E_v$ and $q_v$ in the anticommutator at principal order by the Clifford relations. The connection and terms of weight at least one coupled to $D_v$ have weight at least two. The remaining center derivative coefficients in $Q_v$ start at weight $5/2$ and can pair with the fast leading weight $-1/2$.

In (12) commuting the free scalar $h$ through a lift coefficient adds at most one derivative at weight increment two. At weight five it acts on a coefficient of weight three, of order at most one. All other single center derivative terms act on components of weight at most three, and the perturbed double derivatives on weight zero. Terms without center derivatives cannot give order three from a lift below weight six. Consequently the order-three part of (12) at weight five is just $\mathcal N$ on the order-three part of $V_6$, which lies in the fast complement. The gap forces that part to vanish. This proves Theorem 1. $\square$

## 6. One physical dilation and the unexpanded residual

We first strengthen (3) to permit one $Y\cdot\partial_Y$ acting on each coefficient without increasing the growth index. The ordinary word bound by itself would lose $W^{3/2}$ here.

Let $u$ be $\Phi$ or an internal solution $U_i$ of (10) before the last center transformations, of class $\mathcal B_b$. Its charge $f=q_{v_0}u$ has class at most $\mathcal B_{b-1}$ by the strict margin used in (4). Put $M_W=W^{-9/2+b}$. Cut $u$ to the shell with a slightly enlarged support. Its charge norm costs at most $C M_W/W$. On a two-color tube for this **internal** state, apply the [projection and complement estimates](BFSS-Uniform-Projection.md#3-projection-and-the-complementary-estimate) with radius $W$. They bound the derivative of the projected free nine-dimensional wave and the horizontal base derivatives of the complement by $C M_W/W$. Here we also used the second line of [(6) of the complementary estimate](BFSS-Uniform-Projection.md#2-coercivity-despite-large-frequency-ratios) after subtracting the section. The derivative of the section itself costs $C/W$. This controls the radial part of the internal dilation. For the normal dilation use the scaled internal words: the norm of a normal coordinate times a normal derivative is at most $C M_W$, since the normal length is bounded by $C|[Y,Y]|/W$ on this tube, and the product of a bracket and derivative costs $C W M_W$. The density change in the radial and normal dilation gives bounded multipliers. Outside a fixed smaller tube the bracket length is at least $c W^2$, so the same word bound controls $W\nabla_Y u$ there. These inequalities use smooth localizations at angular scale one, with derivatives $O(1/W)$, and also include the bounded shells by local regularity.

Thus $\|Y\cdot\partial_Y u\|_{\rm shell}\le C M_W$. To add the scaled word estimates, commute this dilation through $q_{v_0}$. Its commutator is a linear combination of the momentum and bracket terms. The new right side in the charge equation, including $Y\cdot\partial_Y f$, costs $C\sqrt W M_W$ with its scaled words by the preceding class bound on $f$, even using the crude derivative loss there. The scaled elliptic argument of Section 2 gives all the word bounds on the dilated $u$. This proves the assertion for (10). The remaining coefficients are formed from these and $\Phi$ by the finite recursions, with homogeneous polynomial multipliers and section derivatives. Dilation preserves those polynomial bounds and the gain (6), by radial differentiation. It commutes through internal letters up to a fixed multiple of the same letter. When using the sharper equation for $q_v U_i$ one differentiates the solved right side of (10), using induction on $i$. This proves the assertion for (3) and the residual estimates below.

### Proposition 2. Residual and local pairing estimates

Take $v=v_0$ and $Z^\circ=Z^\circ_{v_0}$. Write a subscript $d$ for any coefficient of exactly $d$ right-acting center derivatives. The following norms are over $Y,t$ at fixed $c$, on $w\le\epsilon R$. As before use an extension in the external normal variable when projecting, retaining the dimensionless tube cutoff on the actual physical support. For $R$ large,
$$
\begin{split}
\|T_d\|&\le C,\qquad 0\le d\le2,\\
\|[(1-P_L)Z^\circ]_d\|&\le C R^{d-11/2},\qquad
\|[L^* Z^\circ]_d\|\le C R^{d-6},\qquad 0\le d\le3 .
\end{split}
\tag{13}
$$
These bounds allow fixed angular derivatives and one simultaneous dilation of all physical variables on the coefficients.

Let $\zeta=\zeta(|Y|/R)$ be a real smooth cutoff equal to one near zero and supported in $|Y|\le\epsilon R/2$. For each $d',d$ the coefficient pairing, with all indicated derivative indices left free, has an expansion
$$
\int \zeta^2\, T_{d'}^* Z^\circ_d\,dY\,dt
  =\sum_{m=6}^{10}R^{d+d'-m} B_{m,d',d}(c/R)
                             +O(R^{d+d'-10-1/2}).
\tag{14}
$$
The coefficients are smooth on the sphere, independent of the cutoff profile. They vanish for $d+d'>4$. The integral includes the full fiber contraction with the spin metrics.

**Proof.** The first bound follows from (3), including $U_5$ whose class index is strictly below $9/2$. Each $V_j$ has index at most $9/2$; a possible square root of a logarithm at $j=6$ is absorbed by its center decay. For the other bounds, before integration over $Y$ each shell of the raw residual at weight $\lambda$ has bounds
$$
 C R^{d-\lambda} W^{\lambda-1-9/2},\qquad
 C R^{d-\lambda} W^{\lambda-1-13/20-9/2}
\tag{15}
$$
for the full coefficient and its projection by $L^*$ respectively, starting with $\lambda=6$. Indeed the induction of Section 4 gives the first count, and items 3–4 of Section 3 give the second, including the remaining terms on $U_i$ with $\delta_i\ge13/20$. Terms $q_v U_i$ enter the projected equation only at $i$ and are already canceled. These estimates apply to finite Taylor remainders at their first omitted weight. To see this directly, leave $L$ in (7) before expanding, and use the smooth functions of $Y/R$ in (5) and $1-P_L$. A first omitted degree $l$ costs $(W/R)^l$, including differentiated remainders with the word bounds. For the commuting cancellation use the remainder version of (6). Expand the normal coefficients in $R^{-3/2}$ separately with a fixed finite number of extra oscillator moments. The same proof applies after the dilation, by the first part of this section. At $\lambda=6$ the powers of $W$ in (15) are $1/2$ and $-3/20$. Higher powers cost matching factors $W/R$. Squared dyadic summation proves (13).

For (14), pair $L(\Phi+\sum U_i)$ with the projected residual and the other terms with the full residual. At total weight $m$ the worst shell contribution has size
$$
C R^{d+d'-m} W^{m-10-13/20}.
$$
The fast correction on the left gains $3/2$ in the internal exponent instead of $13/20$. Thus through $m=10$ we may integrate the coefficients over all internal variables, with tail beyond a fixed fraction of $R$ bounded by $C R^{d+d'-10-13/20}$. The full normal integral kills half-odd-integer total weights by parity. The terms from $m\ge21/2$ and their Taylor remainders satisfy the displayed error in (14) by the same shell sum. Only a left term through weight four occurs for $m\le10$ since the residual starts at six. The order count in Theorem 1 then gives $d+d'\le4$. All the estimates are uniform in smooth direction frames. $\square$

## 7. The physical cutoff and its source

Put $I$ equal to $T$ times the cutoff $\zeta$ after differentiation, with a smooth normal cutoff in $|z|/R$ equal to one through a smaller tube and a fixed radial cutoff away from the origin. Return to the physical space by the unitary pullback. Then for large $R$ the charge source $Z=Q_{v_0} I-I D_{v_0}$ is the similarly cut $\zeta Z^\circ$ plus
$$
Z_{\rm edge}=[q_{v_0}+D_{v_0},\zeta] L\Phi
\tag{16}
$$
and an error whose $d$-th coefficient in (13) costs $C R^{d-11/2-13/20}$. In (16) the commutator is the derivative of the scalar cutoff with the indicated **slow** Clifford matrices. Its fiber norm is $O(R^{-11/2})$. It has one physical dilation with the same bound. Multiplying (16) by the normal cutoff is understood. Terms on the compact radial transition have smooth bounded coefficients in all these norms and order at most three. Normal cutoff derivatives at large radius give any fixed inverse power by the fast moments. In particular Schwartz center waves give physical charge-domain inputs, by the product rule and graph approximation.

For (16), $w\asymp R$ on the support of the derivative of $\zeta$, which costs $C/R$. The nonfree slow derivative coefficients are $O(R^{-3/2})$ in oscillator moments. By (3), replacing $T_d$ there by $(L\Phi)_d$ costs $C R^{d-9/2-13/20}$ on that shell. These estimates prove the assertion and show that in the pairing of $I$ with the cutoff source, the only contribution through total weight ten comes from
$$
\int \zeta\,\Phi^*[D_{v_0},\zeta]\Phi\,dY.
\tag{17}
$$
The internal symbol term has zero expectation by internal fermion parity. Since $L$ is even and isometric the center matrices pass through. Inner products of the discarded terms have the same error as (14) or better, using the shell bound on this support. The coefficient (17) retains the internal probability distribution; in its leading limit one must use the absolute normalization of that distribution.

[Checks](checks/check_bfss_three_lift.py) test the induction indices, the weighted inverse margins, the last derivative count and the rank-one minor estimate.
