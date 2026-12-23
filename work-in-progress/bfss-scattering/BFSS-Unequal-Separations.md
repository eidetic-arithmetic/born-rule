# Uniform BFSS comparison at unequal separations

The oscillator length of a pair of blocks is the inverse square root of **its own** separation. A third block can be arbitrarily farther away. We keep all these lengths and work directly in a perpendicular slice. A cancellation on internally commuting matrices improves the estimate even for noncommuting ones.

## 1. Main estimate

Fix finite $N$ and a [proper partition with the physical Clifford and exchange conventions](BFSS-Cluster-Thresholds.md#1-operator-and-channels). For each block use its normalized zero state from [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), Theorem 1.1. Let $\Phi$ be their graded tensor product. Fix a real unit spinor $v$. On the exchange-allowed center space write $D$ for its free center charge, $D^2=-\Delta_{Z_\pi}/2$. Denote by $Q_s$ the full slow charge, so $Q_s(f\Phi)=(Df)\Phi$.

For an unordered pair $p=ab$ put
$$
\lambda_p=c_a-c_b,\qquad r_p=|\lambda_p|,\qquad
d=d(c)=\left(\sum_p r_p^{-2}\right)^{-1/2},\qquad
\langle d\rangle=(1+d^2)^{1/2}.
$$
Take $d=0$ at coincidences. This is comparable to the minimum separation, with derivatives of order $l$ bounded by $C_l d^{1-l}$ elsewhere.

### Theorem 1. Third-order decay in the minimum separation

There is a time-independent, possibly $v$-dependent lift $I$ on smooth rapidly decreasing exchange-allowed center spinors with values in the physical charge domain such that
$$
\begin{split}
\|(Q_v I-I D)f\|
 &\le C\sum_{j=0}^5\|\langle d\rangle^{-3}\nabla_c^j f\|,\\
\|I f-J(f\Phi)\|
 &\le C\sum_{j=0}^4\|\langle d\rangle^{-1}\nabla_c^j f\|.
\end{split}
\tag{1}
$$
Here $J$ is the [scalar-center identification](BFSS-Cluster-Wave-Operators.md#2-center-identification-and-dense-packets) with cutoff at small $d$ and tube radius a sufficiently small fixed multiple of $d$. These choices have the same large-time limits as in that paper. The constant in (1) is independent of $\max_p r_p/\min_p r_p$. The lift is used on smooth packets and need only be bounded from the indicated Sobolev space.

## 2. A uniform perpendicular slice

Use the real compact bracket and split colors into the block diagonal part and its orthogonal complement $\mathfrak n$. Write $\Pi_0$ for the former projection and $\operatorname{ctr}$ for the scalar block projection. Set
$$
b=c+Y,\qquad X=\operatorname{Ad}(g)(b+z),\qquad
z_p\in\lambda_p^\perp\otimes\mathfrak n_p,
$$
where $\mathfrak n_p$ denotes the real colors joining pair $p$. Write $P_\parallel,P_\perp$ for the pairwise longitudinal and perpendicular projections of the off-block part of a tuple. Assume $|Y|+|z|<\epsilon d$ for sufficiently small fixed $\epsilon$.

**Injectivity.** Suppose a tuple has two such descriptions at distances $d\ge d'$. For a unit color vector in the second block $j$, decompose it into the original blocks with squared lengths $u_i$. Comparison with the two scalar-center tuples gives $\sum_i u_i|c_i-c'_j|^2\le(2\epsilon d)^2$. Thus $j$ lies near one unique original center. Each original center also has a nearby second center by the reverse test. Since the number of blocks agrees this gives a bijection. The unmatched projection norms are $O_N(\epsilon)$ in either direction, so matched ranks agree. After relabeling and changes of block frames the relative unitary can be taken as $\exp w$, $w\in\mathfrak n$, $|w|\le C_N\epsilon$, by the exponential chart on the compact flag space.

Put $L=|[w,c]|$, so $d|w|\le L$. In conjugating $b+z$, the first variation of $c$ is off-block and the changes beyond $[w,c]$ cost at most $C_N\epsilon L$. For higher brackets start with $[w,c]$ before estimating any other factor. Thus $|c'-c|\le C_N\epsilon L$ and $z'-z=[w,c]+O(\epsilon L)$. Pair the last identity with $[w,c]$. The original $z$ is orthogonal to it, and the new $z'$ is orthogonal to $[w,c']$. The pairing is therefore at most $C_N\epsilon^2 L^2$ in absolute value. It also equals $L^2+O(\epsilon L^2)$, forcing $L=0$. This proves uniqueness modulo block gauge and permutations.

**Differential.** Use perpendicular parallel transport in each normal bundle. The longitudinal part of the change of $z$ due to a center displacement $u$ is
$$
\Gamma_z u\big|_p=-\lambda_p\,\frac{(u_a-u_b)\cdot z_p}{r_p^2}.
$$
Put
$$
L_b w=P_\parallel[w,b],\qquad
M_z w=L_b w+P_\parallel[w,z]-\Gamma_z\operatorname{ctr}[w,z].
$$
At $z=0$, $L_b$ is a direct sum over pairs, with inverse norm at most $C/r_p$ on pair $p$. Indeed at $Y=0$ it is $r_p$ times an isometry there and the perturbation costs $C|Y|$. The rest of $M_z$ has norm at most $C(|z|+|z|^2/d)$, so $M_z$ is invertible. At the identity flag, for a constant ambient variation $\xi$ the coordinate velocities are exactly
$$
\begin{split}
w_\xi &=M_z^{-1}(P_\parallel\xi-\Gamma_z\operatorname{ctr}\xi),
       &w^0_\xi&=L_b^{-1}P_\parallel\xi,\\
\dot b &=\Pi_0\xi-\Pi_0[w_\xi,z],
       &\dot z^\perp&=P_\perp\xi-P_\perp[w_\xi,Y+z].
\end{split}
\tag{2}
$$
These follow by splitting $\xi=\dot b+\dot z^\perp+\Gamma_z\operatorname{ctr}\dot b+[w_\xi,b+z]$ into the three orthogonal parts. The Jacobian relative to the flag volume, $db$ and perpendicular $dz$, is $|\det M_z|$ by elimination. This proves the local diffeomorphism assertion and gives the unitary flat density pullback, including the fixed flag factor and quotient measure.

## 3. A symmetric expression for the charge

Use physical $z$ for normal derivatives. Write $p_b^H$ for horizontal $-i\partial_b$ with $z$ parallel, $p_z$ for the normal momenta, and $\Theta_\xi$ for the constant Clifford symbol of $Q_v$ in an orthonormal ambient basis indexed by $\xi$. The gauge spin generator is $S(w)=-i\,dU(w)$ for the equivariant convention $\psi(\operatorname{Ad}(g)X)=U(g)\psi(X)$. Let $\operatorname{Sym} T=(T+T^*)/2$ denote formal symmetrization in flat measure. Then
$$
Q_v=E+Q_s^H+\mathcal V,
\tag{3}
$$
where $Q_s^H$ is $Q_s$ using the horizontal derivatives. The fast charge $E$ has momentum part
$$
\sum_\xi\Theta_\xi (P_\perp\xi-P_\perp[w^0_\xi,Y])\cdot p_z
$$
and the usual off-block bracket term linear in $z$, obtained from $[b_i,z_j]+[z_i,b_j]$. It has only fast Clifford generators, with the slow parity sign. The rest is
$$
\begin{split}
\mathcal V
 &=\operatorname{Sym}\sum_\xi\Theta_\xi
       \left(U_\xi\cdot p_b^H+V_\xi\cdot p_z+S(w_\xi)\right)
       +\mathcal M([z,z]),\\
 U_\xi&=-\Pi_0[w_\xi,z],\\
 V_\xi&=-P_\perp\big([w_\xi-w^0_\xi,Y]+[w_\xi,z]\big).
\end{split}
\tag{4}
$$
Here $\mathcal M$ denotes the original Clifford contraction of brackets. In particular $U_\xi$ is a vector field coefficient, different from the gauge representation $U$.

Differentiate the equivariant function by (2) before the density change. The gauge derivative is the spin generator as in OpenAI (4.7). Density conjugation adds purely imaginary multiples of self-adjoint symbol matrices, which disappear on formal symmetrization. This step is valid on the physical slice. The unsymmetrized expression after conjugation is symmetric there by unitarity from the ambient charge. The formula and its flat formal adjoint preserve the block-equivariant subspace by covariance. Testing compactly supported equivariant sections against one another therefore identifies the two there. Horizontal transport preserves fiber Lebesgue measure, so the constant slow symbol times $p_b^H$ is already symmetric. This argument retains the orbit-spin contribution through the anticommutator with its Clifford symbol.

## 4. The fast line uniformly over all shapes

Set $t_p=\sqrt{r_p}\,z_p$ with the unitary fiber density factor. Write $W^s$ for oscillator norms of order $s$ in these variables, equivalently for integer $s\ge0$ the sum of norms of words of length at most $s$ in $t,\partial_t$. Work with any required finite list of orders, shrinking $\epsilon$ as needed. Horizontal derivatives at parallel physical $z$ include in $t$ coordinates a dilation generator with coefficients $O(d^{-1})$. This costs at most two extra oscillator orders per derivative.

On the fast space neutral under the block central torus let $E_0=E|_{Y=0}$. By OpenAI (4.11)–(4.12) in the perpendicular slice,
$$
E_0^2=\sum_p r_p \mathcal N_p
\tag{5}
$$
on this space, with $\mathcal N_p$ the sum of oscillator and fermion excitations of pair $p$ above its ground state. The cancellation producing (5) uses neutrality of the total central action. There is one even fast ground vector $\chi_0(c)$ up to phase, tensored with the slow space. Use the equivariant phase of OpenAI §4.2. For $|\zeta|=1/2$,
$$
\|(E_0/\sqrt d-\zeta)^{-1}\|_{W^s\to W^{s+1}}\le C_s .
\tag{6}
$$
Indeed use an occupation basis diagonalizing the torus as well, by taking complex color pairs. In this basis $E_0$ has a uniformly finite number of entries in each row and column. Nonzero entries change the total bosonic number by one, hence preserve the $W^s$ weights up to a fixed ratio. On an excitation of total weighted energy $x=\sum_p r_p\mathcal N_p/d$ the column norm of $E_0/\sqrt d$ is $\sqrt x$. In the formula
$$
(E_0/\sqrt d-\zeta)^{-1}=(E_0/\sqrt d+\zeta)(E_0^2/d-\zeta^2)^{-1}
$$
the column norm thus gains a factor bounded by $C/\sqrt{1+x}$. This controls one oscillator order since $r_p\ge d$. Finite overlap of the columns proves (6).

In pair $p$ the coefficient change of $E-E_0$ has size $O(|Y|/\sqrt{r_p})$ in front of first oscillator words by (2) and the bracket term. Thus $(E-E_0)/\sqrt d$ is small $W^{s+1}\to W^s$. The contour argument of OpenAI Lemma 4.3 gives the exact neutral kernel projection $P$, the unit section $\chi=P\chi_0/\|P\chi_0\|$ and reduced inverse $G=E^{-1}_{\perp}$ extended by zero on this line. The rank stays one in the fast module and the eigenvalue stays zero by fast fermion parity. The line is **also even under $z\mapsto-z$** because this reflection anticommutes with $E$ and the simple line continues the even Gaussian. Consequently $G$ reverses bosonic parity.

For any needed fixed number of base derivatives in scaled frames,
$$
\|\partial_b^j\chi\|_{W^s}\le C d^{-j},\qquad
\|\partial_b^j G\|_{W^s\to W^{s+1}}\le C d^{-1/2-j}.
\tag{7}
$$
At a fixed base point differentiate the resolvent with spectral circle of fixed radius $\sqrt{d_{\rm base}}/2$ in units of the charge. For $j\ge1$ the coefficients of $\partial_b^j E$ in scaled variables of pair $p$ are $O(r_p^{1/2-j})$. They are homogeneous smooth functions of the difference and internal variables on $|Y|/r_p\le\epsilon$. Direction frames have the corresponding derivative bounds using finitely many smooth sphere charts per pair. Thus each such insertion divided by $\sqrt{d_{\rm base}}$ costs at most $C d^{-j}$ between consecutive oscillator spaces. This proves (7) by the resolvent identity, contour projection and reduced inverse. Allow extra input orders for conversion to horizontal derivatives at fixed $z$. In particular $\|\chi-\chi_0\|_{W^s}\le C|Y|/d$. All fast maps include the slow grading when acting on a full spinor.

## 5. Bounds for the remaining coefficients

We use (4) on $d\ge1$, $|Y|\le\epsilon d/4$. Extend the terms involving $M_z^{-1}$ from the tube by cutting their coefficients smoothly to zero at $|z|=\epsilon d/2$, unchanged through $\epsilon d/4$, with even cutoff. Denote this extension by the same letters. It enters intermediate calculations on full oscillator fibers. No extension of the physical charge is needed on the final cut support.

Split $\mathcal V$ by bosonic parity and put slow derivatives on the right. We use the following bounds in maps $W^{s+m}\to W^s$ with a fixed finite loss $m$ for any finite number of derivatives:
$$
\begin{array}{c|cc}
 &\text{even}&\text{odd}\\ \hline
\text{coefficient of }p_b^H &O(d^{-3})&O(d^{-3/2})\\
\text{remaining operator} &B_0+O(d^{-4})&O(d^{-5/2}).
\end{array}
\tag{8}
$$
Here $B_0=O(d^{-1})$ consists of the symmetrized vertical momentum with $V_\xi$ linearized at $z=0$, the symmetrized spin term with $w_\xi^0$, and the quadratic bracket term. It uses the full polynomial coefficients on the fiber. Each extra base derivative costs another $d^{-1}$, allowing extra oscillator orders.

Here are details of the estimates. Put $\|w\|_*=\max_p r_p |w_p|$. Then $\|L_b^{-1}\|_{\rm ordinary\to *}\le C$ and $\|w_\xi^0\|_*\le C$. The perturbation in $M_z$ acting on $w$ costs $C(|z|/d+|z|^2/d^2)\|w\|_*$. For $\Gamma_z\operatorname{ctr}\xi$ the bound is $C|z|/d$. Thus in the Taylor expansion of $w_\xi$ in $z$ each extra degree $l$ has bound $C_l(|z|/d)^l$ in the star norm. The same estimates for Taylor remainders follow from the inverse identity on the small tube. In $t$ variables each degree costs $d^{-3/2}$ times a power of $1+|t|$. Differentiated remainders have the same $d$ powers: each $t$ derivative in the inverse formula replaces a factor $z_p$ by $r_p^{-1/2}$, and a base derivative of an inverse or direction incurs at most $C/d$ relative to the indicated scale. For the cutoff region use $|t|\ge c d^{3/2}$ to absorb any needed finite inverse powers by extra oscillator orders.

This gives the row for $U_\xi$ since it costs one additional $z$ in the ordinary norm times $1/d$. Differentiating that coefficient in symmetrization costs another $1/d$. The spin term has size $C/d$ at degree zero, with each extra degree costing $d^{-3/2}$. For the vertical velocity use
$$
\sqrt{r_p}\,|[w,Y]_p|\le C |Y|\,\|w\|_*/\sqrt{r_p},
\qquad
\frac{\sqrt{r_{ac}}}{r_{ab}\sqrt{r_{bc}}}\le \frac{2}{d}.
\tag{9}
$$
The second inequality follows from $r_{ac}\le r_{ab}+r_{bc}$. It applies to every off-block term in $[w,z]$, since a nonzero contribution joins two adjacent edges of a triangle. The first term of $V_\xi$ includes $w-w^0$, so its linear contribution costs at most $C\sqrt d\,d^{-3/2}=C/d$ using $|Y|\le\epsilon d$. The second term costs $C/d$ at first degree by (9). These bounds already include the factor from $p_z$. Subsequent degrees cost $d^{-3/2}$ each, and the vertical momentum reverses the parity of the coefficient. The bracket multiplier has size $O(d^{-1}|t|^2)$. This proves (8), including divergence terms in the symmetrized expressions.

## 6. Compression on the internally commuting locus

Write $T_0$ for multiplication by $\chi$ and
$$
K=Q_s^H T_0-T_0 Q_s+B_0 T_0 .
$$
This is order zero in slow derivatives, since $T_0$ has even fast grading and the full slow multiplier passes through it. We claim
$$
T_0^* K=0\quad\text{when all the internal tuples commute},\qquad
\|P K\|\le C |Y|^2 d^{-3}
\tag{10}
$$
as maps on the slow spin fiber. Here commutation is required separately inside each block. The second assertion follows from the first: $T_0^* K$ is $O(d^{-1})$ with second $Y$ derivatives $O(d^{-3})$ by (7)–(8). At $Y=0$ every single coordinate direction in the internal space gives a line of commuting tuples. Thus all first partial derivatives vanish there.

To prove the first assertion diagonalize each internal tuple by block gauge. On a real two-color plane joining one diagonal entry of each of two distinct blocks set $\Lambda$ equal to their actual nine-vector difference, and $e=\lambda_p/r_p$. The longitudinal equation in (2) at $z=0$ eliminates precisely the $e$ momentum of this plane using $e\cdot\Lambda\ne0$. Thus on the plane $E$ is the scalar-center oscillator in the $e$-slice with difference $\Lambda$, as in OpenAI (4.8) and §4.2. There is a product of the corresponding real positive normalized Gaussians and spin ground lines killed by $E$. This vector is neutral, so uniqueness from Section 4 identifies the line even if the internal diagonal entries are repeated. No oscillator joining two entries **within** one block is introduced.

* **Derivative of the section.** Along diagonal displacements the product just given has zero Berry form. The Gaussian in any real parallel frame is normalized and real. Each spin section is parallel in the phase of OpenAI §4.2. Its overlap with the reference spin section for $\lambda_p$ is real, since a spatial rotation exchanges the two unit directions, and positive by proximity. Thus the product is in the phase of $P\chi_0/\|P\chi_0\|$. At a diagonal tuple the Berry covector is invariant under the diagonal block torus by equivariance, and so vanishes on every off-diagonal internal direction too. This handles $T_0^*(Q_s^H T_0-T_0Q_s)$.
* **Vertical derivative and quadratic potential.** The expectation of the symmetrized real vector field times $-i\partial_z$ on a real Gaussian is zero by integration by parts. The spin matrix $\Theta_\xi$ is independent of $z$. The covariance on each real color plane is a symmetric spatial matrix times the color identity and different planes are independent. Hence the mean of $[z_i,z_j]$ is zero.
* **Orbit spin.** Only off-block $\xi$ contribute to $w_\xi^0$. The purely fast part of the quadratic spin generator has zero contraction with a single extra fast generator by parity. There is no slow-slow part because $[\mathfrak n,\mathfrak k_0]\subset\mathfrak n$ for block diagonal colors $\mathfrak k_0$. In the mixed part, symmetrization with the outer fast Clifford generator replaces the fast two-point function by its skew part: moving the surviving slow generator through the outer one gives the minus sign. For off-diagonal slow colors the contraction vanishes by diagonal torus covariance. For a diagonal slow color $q$ it reduces on each real cross plane to the calculation of OpenAI (4.17), with that plane's own $e,\Lambda$. Indeed the skew two-point function has color factor $J_p$, the complex structure on the plane. The inverse in (2) uses $(e\cdot\Lambda)^{-1}J_p^{-1}$ up to the bracket sign, and $K_q=\operatorname{ad}(q)$ preserves the plane. The color factor is proportional to
  $$
  \operatorname{Tr}(J_p K_q J_p^{-1})=\operatorname{Tr}(K_q)=0 .
  $$
  The spin coefficient can depend on the plane and its direction. The scalar part of the contraction is absent in the symmetrized formula of Section 3.

These identities prove (10). Merely using the value at $Y=0$ would lose one inverse power in (1).

## 7. Eliminating the fast output

Temporarily work before cutting the output, using the extension in Section 5. All the formulas are bundle maps, with composition on the right by slow operators in the fixed slow coordinates. Define
$$
\mathcal A(T)=(Q_s^H+\mathcal V)T-T Q_s,\qquad
T_{j+1}=-G\,\mathcal A(T_j),\quad 0\le j<4.
\tag{11}
$$
The maps are block-equivariant and permutation-compatible. In particular they act on neutral fast fibers since the central torus fixes every slow variable. Put $T=\sum_{j=0}^4 T_j$. The identity $EG=1-P$ gives exactly
$$
(E+Q_s^H+\mathcal V)T-TQ_s
     =\sum_{j=0}^3 P\mathcal A(T_j)+\mathcal A(T_4).
\tag{12}
$$

We record the order estimates including slow derivatives. Use words in $p_b$ and multiplication by individual internal brackets $[Y_i,Y_j]$, with word length counting each of these factors as one. A coefficient of size $d^{-a}$ below is a spin-to-oscillator map bounded by $C_s d^{-a}$ in the required $W^s$ norms with its base derivatives gaining the corresponding powers of $d^{-1}$. The estimates are local in frames with uniform constants. Only finitely many oscillator orders are used: starting at the final norm, allow finitely many extra orders for each of the four compositions, (8), and conversions of horizontal derivatives. Choose the neighborhood in Section 4 after this finite list is fixed.

By (7)–(8) and the product rule,
$$
\begin{array}{c|c|c}
 &\text{maximum word length}&\text{coefficient bound}\\ \hline
\mathcal A(T_0)&1& C d^{-1}\\
T_j,\ 1\le j\le4&j&C d^{-1-j/2}\\
\mathcal A(T_j),\ 1\le j\le4&j+1&C d^{-1-j/2}.
\end{array}
\tag{13}
$$
For the first line the uncanceled slow derivative acts only on $\chi$. The induction uses that multiplication by $G$ costs $d^{-1/2}$, whereas left or right slow charge action adds at most one letter. A left derivative can also differentiate a coefficient. One need never commute an internal derivative past a bracket: the resulting product can be left as an ordered word. This avoids assuming commutation between a spin coefficient and an internal charge.

The projected terms in (12) are smaller. By (8), (10) and parity of $T_0$, $P\mathcal A(T_0)$ is bounded by $C d^{-3}$ times words through length one and the additional multiplier $|Y|^2$ on the undifferentiated input. For $j\ge1$, $PT_j=0$ coefficientwise, so
$$
P\mathcal A(T_j)= [P,Q_s^H]T_j +P\mathcal V T_j .
$$
Here $P$ commutes with the slow spin matrices, and $[P,Q_s^H]$ is a coefficient of size $O(d^{-1})$ by (7). Thus for $j\ge2$ the projected terms are $O(d^{-3})$ or smaller in the sense of (13). For $j=1$ use bosonic parity. The odd part of $\mathcal A(T_0)$ is $O(d^{-3/2})$ by (8), so the **even** part of $T_1$ is $O(d^{-2})$ by the parity reversal of $G$. Its odd part is $O(d^{-3/2})$. The commutator with $P$ preserves bosonic parity and kills the odd part since both $P$ and its derivatives annihilate odd sections. Only the odd part of $\mathcal V$ can return an odd section to the even ground line, at cost $d^{-3/2}$. This proves the $d^{-3}$ bound for $j=1$ too. Finally $\mathcal A(T_4)$ already has that bound in (13).

## 8. Internal regularity and cutoffs

The following estimate explains why five-letter words can be used despite the valleys of the internal potentials. On a shell $1+|Y|\asymp L\ge1$ let $Z_\nu$ range over internal momenta and individual bracket multipliers divided by $\sqrt L$. For each fixed $m$ the internal zero state satisfies
$$
\|Z_{\nu_1}\cdots Z_{\nu_m}\Phi\|_{\rm shell}
     \le C_m\|\Phi\|_{\rm enlarged\ shell}.
\tag{14}
$$
One may use the joint internal space, with $H_{\rm int}$ the sum of its block Hamiltonians. It has the ordinary elliptic expression on invariant vectors by compact averaging of tests, so $\Phi$ is smooth locally. On the enlarged shell $H_{\rm int}/L$ is a positive sum of the squares of the $Z_\nu$ with fixed coefficients plus a bounded matrix multiplier. All commutators of two $Z_\nu$ are bounded multipliers there by linear growth of the derivative of a bracket. Their repeated scaled derivatives are bounded too, as are those of the matrix multiplier. Therefore commuting $H_{\rm int}/L$ past a word of length $m$ gives bounded coefficients times words of length at most $m$. Test the equation for that word on $\Phi$ against itself times a squared shell cutoff. Integration by parts controls the next letter, since the potential squares are multiplication operators and the cutoff derivative divided by $\sqrt L$ is bounded. Cauchy–Schwarz bounds the sources by the norms through length $m$ on a slightly larger shell. Nested cutoffs prove (14) by induction, using the full differential expression on the possibly noninvariant word outputs. This also covers a bounded ball.

It follows from (14) and [the zero-state moments](BFSS-Cluster-Moments.md#1-zero-modes-and-the-annular-estimate) that an unscaled word of length $m$ on $\Phi$ has any additional moment $\alpha\ge0$ with $\alpha+m/2<9/2$. Indeed the moments of the joint tensor are finite by the individual bounds and the finite number of factors. Sum the squared shell bounds with weight $L^{2\alpha+m}$. In particular all words needed in (12)–(13) are square-integrable, and so is $|Y|^2\Phi$.

Define $I f$ in the flat pullback by multiplying $T(f\Phi)$ **after** differentiation by a smooth cutoff to $d\ge1$, equal to one for $d\ge2$, and a smooth invariant cutoff to $|Y|+|z|<\epsilon d/4$, one on a smaller tube. Use a smooth function of $(|Y|^2+|z|^2)/d^2$ for the latter. Then return by the inverse unitary pullback. All coefficients in (12) agree with their unextended expressions where required. The commutator of the physical charge with the tube cutoff costs $C/d$ by (2), which bounds the coordinate velocities uniformly. On its support either $|z|\gtrsim d$, controlled by arbitrarily many of the chosen finite oscillator moments, or $|Y|\gtrsim d$. For the latter use the second moment of $\Phi$ on $T_0$, a half moment on the one-letter words of $T_1$, and (13) directly for $j\ge2$. Thus even the cutoff errors obey the first estimate of (1). The derivative of the $d$ cutoff is confined to bounded $d$ and causes no loss. The domain assertion follows from the distributional calculation and OpenAI Lemma 2.3. Equivalently add a large compact cutoff and use the graph bounds to remove it.

For the second estimate of (1) use the same cutoffs for $J$. The pointwise fast norm difference for the first term is at most $C|Y|/d$ by (7). The other terms obey (13). Integration over the internal variables by (14) and over the centers proves both estimates, first for compact center data and then by approximation. This proves Theorem 1. $\square$
