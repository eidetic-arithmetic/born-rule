# The first continuous spectral density of every finite BFSS Hamiltonian

We compute the first nonanalytic term of the physical resolvent at zero energy. Two finite-rank terms survive. One comes from constant asymptotic data on the binary channels, now solved for **all sixteen charges at once**. The other comes from the normalizable threshold state itself, even after its pole is removed. This second term can be missed if subtracting the eigenprojection is assumed to preserve rapid spatial decay.

## 1. Result

Fix any $2\le N<\infty$ and the undeformed physical relative Hamiltonian $H=H_N=Q_v^2$ for real unit $v$. Use the weighted spaces $L_a$ of [the weighted charge theorem](BFSS-Weighted-Charge.md#1-spaces-and-statements), the unique normalized state $\Phi$ of [OpenAI, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), $P=|\Phi\rangle\langle\Phi|$ and $P^\perp=1-P$. All negative powers below are **reduced**, zero on the state line, applied to their natural domains or as the indicated pairings. The large-radius coefficient of $\Phi$ in each binary partition $\pi$ is $a_\pi$ in [the ordinary full-sphere convention](BFSS-Binary-Tails.md#theorem-1-expansion-in-the-physical-norm). Put
$$
 \Omega=|S^8|,\qquad
 B_N=\sum_\pi |a_\pi|^2
    =1890\sqrt N\sum_{m=1}^{N-1}[m(N-m)]^{3/2},
$$
by [the all-size tail formula](BFSS-All-Size-Amplitude.md#8-total-bound-state-tail). Let $\mathcal C_N$ be the sum over these unordered pairs of the constant angular values in the slow spin module, with ordinary Euclidean spin norm in each summand. At equal sizes the value must be even. Its dimension is $128(N-1)$.

### Theorem 1. Threshold expansion and simultaneous constant solutions

There is a linear map $\Xi:\mathcal C_N\to\bigcap_{s>9/2} L_{-s}$ annihilated distributionally by every $Q_v$. Its leading constant on each binary channel is the prescribed value. Every simultaneous zero solution of weight $-9/2-\epsilon$ for $0<\epsilon<1/20$ is uniquely $\Xi \xi+c_0\Phi$. The normalization of $\Xi$ is specified by (5) below. Set
$$
 \boxed{\displaystyle
 \mathcal D_N=\frac{1}{(2\pi)^9}
   \left(\Omega\,\Xi\Xi^*+\frac{\Omega^2}{81} B_N\,P\right).}
\tag{1}
$$
For every $s>9/2$ the following holds in operator norm from $L_s$ to $L_{-s}$ at $E=k^2/2$, $k\downarrow0$:
$$
\boxed{\displaystyle
 (H-E\mp i0)^{-1}=
 -\frac{P}{E}+\sum_{j=0}^3 E^j H^{-j-1}
      \ \pm i\pi k^7\mathcal D_N+o_{\rm op}(k^7).}
\tag{2}
$$
The first continuous density with respect to **energy** is consequently $k^7\mathcal D_N+o_{\rm op}(k^7)$. The rank of $\mathcal D_N$ as a weighted form is exactly $128(N-1)+1$. In particular
$$
 \mathbf1_{(0,E]}(H)=\frac{k^9}{9}\mathcal D_N+o_{\rm op}(k^9).
\tag{3}
$$
The weights are relevant. The input $\Phi$ itself does not belong to $L_s$ here. Formula (1) does not imply a continuous component in its spectral measure.

## 2. Reduced inverses and a spatial limiting absorption bound

For $0\le a<7/2$,
$$
 \|Q_v^{-1} f\|_{L_a}\le C_a\|f\|_{L_{a+1}}.
$$
Indeed project off the zero state before using [the inverse estimate (5)](BFSS-Weighted-Charge.md#theorem-1-exact-exterior-bound-fredholm-criterion-and-index). This projection is bounded on $L_{a+1}$ since $a+1<9/2$. Denote the full dilation generator by $A$. The [physical dilation estimate](BFSS-Composite-Lifts.md#4-a-dilation-estimate-in-every-finite-valley) gives
$\|\langle A\rangle Q_v^{-1}f\|\le C\|w f\|$.
It follows that the reduced real-energy resolvent $R(E)=(H-E\mp i0)^{-1}P^\perp$ obeys
$$
 \boxed{\displaystyle
 |k^2\langle f,R(E)g\rangle|
 \le C\,M_k(f) M_k(g),\qquad
 M_k(f)=\min\{\|\langle A\rangle f\|,\ k\|w f\|\}.}
\tag{4}
$$
Use either finite norm when the other is infinite. The all-dilation bound follows from [the scaled boundary theorem](BFSS-Threshold-Boundary.md#theorem-1-boundary-comparison) and $\Phi\in D(A)$. For a spatial weight on one side write $P^\perp f=Q_v Q_v^{-1}f$ and move the charge onto the scaled resolvent. The operator $(Q_v/k)k^2 R(E)$ has the same dilation bound by partial fractions in $Q_v/k$ at $\pm1/\sqrt2$. This gains the factor $k$ on that input. For spatial weights on both sides use $Q_v R(E) Q_v=P^\perp+E R(E)$. All identities hold first at a positive imaginary height with the complex spectral parameter in place of $E$, then by continuity in the weighted pairings. These four bounds give (4), also with the two arguments reversed. In particular $w^{-1}R(E)w^{-1}$ is uniformly bounded down to zero. The Euclidean nine-dimensional free charge satisfies the corresponding statements with $w$ replaced by the actual radius by Hardy's inequality and $\|A f\|\le C(\|f\|+\|\,|c|D f\|)$. The latter follows by applying the free gradient bound to $|c|f$. The free boundary bound follows either from radial Fourier coordinates or the dilation proof in the cited theorem.

For $f\in L_s$, $s>9/2$, set $\rho_f=\langle\Phi,f\rangle$ and $u_j(f)=Q_v^{-j} f$, $1\le j\le4$. The inverse estimate iterated gives $\|u_j\|_{L_{4-j}}\le C\|f\|_{L_s}$. Here and below one can start with any exponent strictly below $9/2$ on the input and subtract one per inverse as long as the output exponent stays nonnegative. In (2) the coefficient $H^{-j-1}$ is the bounded form $\langle u_{j+1}(f),u_{j+1}(g)\rangle$, independent of $v$.

## 3. Four inverse charges and two angular modes

Choose $0<\epsilon<\min(1/20,s-9/2)$. In each binary channel use $R=|c|$, $n=c/R$, $C(n)=C_{\pi,v}(n)$ and the unit singlet $Y(n)$ of [the flux calculation](BFSS-Weighted-Charge.md#6-the-missing-linear-combination). We claim there is an $\eta=\eta_f\in\mathcal C_N$ independent of the unit spinor $v$ such that the following table gives $u_j$ modulo $L_{9/2-j+\epsilon}$. The table entries are lifted by the sum of the scalar-center $J_\pi$, with a cutoff at bounded center radius as usual. All errors are bounded in the indicated norm by $C\|f\|_{L_s}$, as are the coefficient maps. We write
$$
 \boxed{\quad \Xi^* f=\eta_f .\quad}
\tag{5}
$$
In the table write $\eta=\eta_{f,\pi}$, $a=a_\pi$ on each row.
$$
\begin{array}{c|c|c}
 j&\text{radial factor}&\text{angular coefficient}\\ \hline
 1&R^{-8}&
   i\sqrt2\, C(n)\big(\eta/\Omega+\rho_f a Y(n)/9\big)\\[2pt]
 2&R^{-7}&
   2\eta/(7\Omega)-\rho_f a Y(n)/9\\[2pt]
 3&R^{-6}&
   i\sqrt2\, C(n)\big(\eta/(7\Omega)+\rho_f a Y(n)/63\big)\\[2pt]
 4&R^{-5}&
   2\eta/(35\Omega)-\rho_f a Y(n)/126
\end{array}
\tag{6}
$$

**Proof.** In passing charges through the table use the corrected lifts $I_\pi$ of [the unequal-separation estimate](BFSS-Unequal-Separations.md#theorem-1-third-order-decay-in-the-minimum-separation). On fixed smooth angular data with any of these radial powers the difference of the two lifts gains one radial power in shell norm and the charge intertwining error gains three, by [the scaled test bounds (11)](BFSS-Weighted-Charge.md#4-crossing-one-exceptional-weight). Write the uncut center entries as $p_j$. Their free charge equations are
$$
 D p_1=-\rho_f a R^{-9}Y(n),\qquad Dp_j=p_{j-1}\quad(2\le j\le4)
 \quad\text{off zero.}
\tag{7}
$$
This follows from the polar formula in [Section 2 of the weighted charge theorem](BFSS-Weighted-Charge.md#2-the-free-angular-operator). The angular eigenvalues of $B$ on $\eta,C(n)\eta,Y,C(n)Y$ are $0,8,9,-1$ respectively. In particular the $Y$ term of row one is forced by the right side, even for a compactly supported $f$.

In detail $Q_v u_1=f-\rho_f\Phi$. Subtract the corrected lift of just the $\rho_f$ term of row one. By (7) and [the binary remainder estimate](BFSS-Binary-Tails.md#theorem-1-expansion-in-the-physical-norm), the remaining charge is in $L_{9/2+\epsilon}$. The state being solved for is already in $L_{7/2-\epsilon}$ by the inverse bound. Apply [the asymptotic quotient](BFSS-Weighted-Charge.md#lemma-3-the-asymptotic-quotient) at $\delta=7/2$. Exactly the binary data $C(n)\eta$ occur there, and the coefficient convention of row one defines $\eta$. The bounds on the coefficients and remainder follow either from that proof or by the closed graph theorem on the space with norm $\|u\|_{L_{7/2-\epsilon}}+\|Q_vu\|_{L_{9/2+\epsilon}}$. Indeed the decomposition there is unique and convergence of the two terms in their target spaces implies equality of their sum in $L_{7/2-\epsilon}$.

Subtract the corresponding corrected lift in each next row. Equation (7) puts the charge of the remainder in $L_{9/2-(j-1)+\epsilon}$, with the stated bound, using the previous row and the lift estimates. Its component along $\Phi$ is bounded in ordinary norm and its orthogonal part satisfies the inverse bound at exponent $9/2-j+\epsilon<7/2$. This proves the assertion inductively. Changing all resulting leading terms from $I_\pi$ to $J_\pi$ is harmless at these exponents. In row two $u_2=H^{-1}f$ is independent of $v$. The second angular term there is also independent of $v$. The $R^{-7}$ coefficients are unique, since a nonzero scalar lift of such data fails to belong to $L_{5/2}$ by the full-sphere norm on disjoint binary tubes. Hence $\eta_f$ is independent of $v$. The same reasoning proves compatibility of the coefficient on all the input spaces. This proves (6).

## 4. A common solution for all charges

Equation (5) defines $\Xi$ by weighted duality on every $L_s$ above. For a compact smooth physical test $g$, take $f=Q_v g$. Then $\rho_f=0$ and $u_1=P^\perp g$, which has no $R^{-8}$ term. Thus $(\Xi^* Q_v)g=0$. Since $\Xi$ is independent of $v$, every charge annihilates its range. By [the negative-root data](BFSS-Weighted-Charge.md#theorem-2-generalized-zero-solutions-and-their-leading-data) its only possible growing data in $L_{-9/2-\epsilon}$ are constants on the binary channels.

We check their values, including the normalization in (6). For $\xi\in\mathcal C_N$ let $V_\xi$ be the inner-cut corrected lift of
$$
       \frac{i\sqrt2}{\Omega}R^{-8} C(n)\xi_\pi .
$$
It is in the physical charge domain, and $Q_v V_\xi\in L_{9/2+\epsilon}$ by the three-power gain and the free equation off zero. We may use $s=9/2+\epsilon$ in (5). Since $Q_v^{-1}Q_v V_\xi=P^\perp V_\xi$, row one gives $\eta_{Q_v V_\xi}=\xi$. Pair $\Xi\xi'$ with $Q_v V_\xi$ and move the charge onto a smooth cutoff $\chi(r/L)$ as in [the linear flux (17)](BFSS-Weighted-Charge.md#6-the-missing-linear-combination). Writing $\widetilde\xi'$ for the leading constants of $\Xi\xi'$, the boundary integral is
$$
 \langle\Xi\xi',Q_v V_\xi\rangle
 =-\lim_{L\to\infty}\langle\Xi\xi',[Q_v,\chi(r/L)]V_\xi\rangle
 =\sum_\pi (\widetilde\xi'_\pi)^*\xi_\pi .
$$
Indeed the factors $-i/\sqrt2$ and $i\sqrt2/\Omega$ multiply to $1/\Omega$, $C(n)^2=1$, and the radial power is $R^{8-8}$. The incoming remainder in $L_{-9/2+\epsilon}$ gives a vanishing error against the outgoing $O(L^{-7/2})$ shell norm and $L^{-1}$ derivative. Replacing the two lifts and the radial arguments uses the first moments as in the cited flux proof. But by (5) the left side is $(\xi')^*\xi$, proving the prescribed leading values. Subtracting these values by $\Xi$ from any simultaneous solution leaves an ordinary zero state by the central weight interval in [Theorem 1 there](BFSS-Weighted-Charge.md#theorem-1-exact-exterior-bound-fredholm-criterion-and-index). This also proves the linear independence of $\Phi$ and all the columns of $\Xi$.

## 5. Only the last row reaches the first continuous coefficient

The spectral inverse identity on $P^\perp$ gives
$$
 \langle f,R(E)g\rangle
  =\sum_{j=0}^3 E^j\langle u_{j+1}(f),u_{j+1}(g)\rangle
       +E^4\langle u_4(f),R(E)u_4(g)\rangle .
\tag{8}
$$
Use it first off the axis. The boundary is legitimate: (6) gives $\|u_4\|_{r\asymp L}\le C L^{-1/2}$ and $\|u_3\|_{r\asymp L}\le C L^{-3/2}$ uniformly on the unit input ball. Since $Q_vu_4=u_3$, [the dilation bound](BFSS-Composite-Lifts.md#4-a-dilation-estimate-in-every-finite-valley) gives for smooth shell cutoffs
$$
 \|\langle A\rangle\chi_L u_4\|\le C L^{-1/2}.
$$
For the inner ball use $L=1$. Thus the global dilation graph norm is bounded. By (4), for the two arguments of the last pairing after multiplication of the resolvent by $k^2$, the cost per shell on either side is
$$
 C\min(1,kL)L^{-1/2}.
$$
It sums to $C k^{1/2}$, with the parts $kL<\delta$ or $kL>\delta^{-1}$ costing at most $C k^{1/2}\sqrt\delta$. These same estimates hold for the free row four over all homogeneous shells, including arbitrarily small radius.

Let $p_4(f)$ denote the uncut free binary row four. We obtain, in norm of forms on $L_s$,
$$
 \lim_{k\downarrow0} k\langle u_4(f),R(E)u_4(g)\rangle
  =\sum_\pi\langle p_{4,\pi}(f),
      (h_\pi-1/2\mp i0)^{-1}p_{4,\pi}(g)\rangle ,
\quad h_\pi=-\Delta_c/2 .
\tag{9}
$$
On the right use the convergent sum of annular pairings. Here is a justification on fixed smooth truncated annuli $\delta\lesssim kr\lesssim\delta^{-1}$. The maps $k^{-1/2}u_4$ with these cutoffs have uniformly bounded dilation graph norm. By (6) they equal the scalar lifts of $\mathsf U_{1/k}p_4$ with the corresponding scaled cutoffs, up to $o_{\rm op}(1)$ in ordinary norm. This uses $R^{-5}=k^{1/2}k^{9/2}|kc|^{-5}$ and the first-moment control on moving a radial cutoff onto the center. These free lift images have uniformly bounded physical dilation graph norm by the scaled Gaussian, the internal first dilation norms and homogeneity of the tube; equivalently use the derivative estimates of [the boundary comparison](BFSS-Threshold-Boundary.md#6-comparison-on-the-continuous-spectrum). Removing $P$ on such annuli costs $o(1)$ in norm by the bound-state shell norm.

At a fixed nonreal scaled spectral parameter one can therefore replace both inputs by these lifts. The [infrared norm comparison](BFSS-Infrared-Resolution.md#theorem-1-operator-norm-comparison) applies to the resolvent. In the two factors $J^*J$ adjacent to the comparison resolvent insert on that resolvent the free momentum projection through $k^{1/2}$, retaining the scalar summand. Its complement costs $O(k)$ there. The dilated free inputs are in this projection up to $o(1)$ since their undilated maps have finite-dimensional smooth range. Estimate (14) of [the comparison proof](BFSS-Infrared-Resolution.md#5-almost-orthogonality-of-the-comparison-spaces) removes both $J^*J$ on these projections. This gives (9) with the indicated annuli and a fixed imaginary part. Pass uniformly to the boundary by [the real-energy theorem](BFSS-Threshold-Boundary.md#theorem-1-boundary-comparison) and the graph bounds. Finally the two geometric sums above remove the scaled cutoffs uniformly. The proof uses norm approximation at fixed imaginary height before taking the boundary, without inferring graph convergence from ordinary norm convergence.

## 6. The free integral

In the unitary Fourier convention,
$$
 \widehat p_{4,\pi}(f)(p)=
 \frac{4}{(2\pi)^{9/2}|p|^4}
 \left(\eta_{f,\pi}+\frac{\Omega}{9}\rho_f a_\pi Y(\widehat p)\right).
\tag{10}
$$
Indeed $h_\pi p_4=p_2$ with no point defect by degree, and
$$
 h_\pi p_2=\eta_{f,\pi}\delta_0-\rho_f a_\pi\,\operatorname{pv}(R^{-9}Y(n)).
$$
The radial constant uses $-\Delta R^{-7}=7\Omega\delta_0$. The degree-two angular part cannot contribute a delta by its zero mean, or by direct angular integration with a cutoff at small $R$. Its principal value has Fourier transform $-\Omega Y(\widehat p)/(9(2\pi)^{9/2})$ by [the traceless Hessian identity](BFSS-Constituent-Exchange.md#3-moving-the-free-equation-to-a-pair-diagonal). Homogeneity excludes an additional distribution at $p=0$ in (10).

The annular interpretation of (9) agrees with using (10) in the ordinary free resolvent integral. Near and on the unit momentum sphere, Fourier transforms with outer spatial cutoffs converge smoothly by dyadic integration by parts off zero momentum, and small spatial radii give absolute convergence with any fixed momentum derivatives. At small momentum the multiplier is bounded, the omitted outer tail is small in $L^2$ and the omitted inner ball is small in $L^1$ in position. For large momentum the multiplier is bounded by $C|p|^{-2}$, and the inner ball error tends to zero after one inverse momentum factor by the free dual Hardy inequality, since its radius-weighted norm is $O(\sqrt\delta)$. The outer tail is again small in $L^2$. This justifies the passage including the real principal value.

The angular constant and $Y$ are orthogonal, and the square of the radial factor $|p|^{-4}$ cancels the radial Jacobian. The resulting scalar integral is
$$
 \int_0^\infty \frac{d\lambda}{\lambda^2/2-1/2\mp i0}
 =\pm i\pi .
$$
The real principal value vanishes by the logarithmic primitive of $2/(\lambda^2-1)$ and the imaginary part is the delta at one. Therefore (9) equals $\pm16 i\pi\langle f,\mathcal D_N g\rangle$. Since $E^4=k^8/16$, this proves (2) by (8). For the positive density take the difference of the two boundary values divided by $2\pi i$. The continuous spectrum there is absolutely continuous by [the spectral theorem for the finite systems](BFSS-Spectral-Type.md#theorem-1-spectral-decomposition) and [the gap in the positive point spectrum](BFSS-Point-Gap.md#theorem-1-gap-in-the-point-spectrum). Spectral integration with $dE=k\,dk$ proves (3). The rank statement follows from Section 4 and $B_N>0$. $\square$

[Checks](checks/check_bfss_local_density.py) test the two angular recursions, the pole and continuum normalization and the shell estimates. The projection (3) excludes the eigenvalue at zero. The result concerns physical states localized by the indicated spatial weights, with no rotation cutoff.
