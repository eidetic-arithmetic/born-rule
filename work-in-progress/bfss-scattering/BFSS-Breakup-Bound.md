# A power bound for physical three-particle breakup

Use the relative size-three undeformed Hamiltonian and the [complete particle representation](BFSS-Particle-Space.md#theorem-1-fock-representation-and-collision-operator) with the internal zero state of [OpenAI, Theorem 1.1 and Proposition 2.5](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). At sufficiently small positive energy $E=k^2/2$ the open partitions are $1+2$ and $1+1+1$. Denote the scattering block from the first to the second by $B(k)$.

### Theorem 1. Uniform breakup probability

In energy-fiber operator norm,
$$
             \|B(k)\|\le C k^5,\qquad
       0\le 1-S_{12}(k)^*S_{12}(k)\le C^2 k^{10}1 .
$$
The first assertion uses almost every energy, the second the continuous elastic representative. The same probability bound holds in reverse by the two-sided block identities and invertibility of $S_{12}$ near identity. This improves the [little-oh bound at power nine](BFSS-All-Size-Amplitude.md#theorem-1-all-binary-splitting-coefficients-and-all-massless-pair-amplitudes). It leaves a gap to the order-eighteen optical question.

## 1. A charge source modulo changes of comparison wave

Fix one real unit charge label. Write $T=T_+(k)$ for the outgoing transform, $d$ for the free binary charge divided by $k$ on shell, and $d_*$ for its all-channel counterpart. Use the [three-color lift](BFSS-Three-Color-Lift.md#7-the-physical-cutoff-and-its-source) $I$ and write $G=(QI-ID)\Gamma_k^*$. On a source map $G$ define
$$
       \mathcal L(G)=d_* kT G+kT G d .
$$
The incoming binary column of $S-1$ is $-2\pi i\mathcal L(G)$. Indeed integrate the derivative of the identified evolution from negative to positive time on free packets, apply the outgoing spectral transform and use Fourier inversion in energy. The source is $QG+kGd$ as in [the stationary calculation](BFSS-Three-Color-Source.md#1-the-stationary-formula-in-charge-variables). Its one-position-moment continuity on compact positive energy intervals there justifies diagonal evaluation by the [transform bounds](BFSS-Threshold-Transform.md#theorem-1-norm-comparison-on-all-open-channels), equivalently by Abel regularization. Moving $Q$ onto the output gives the formula.

We may add $QF-kFd$ to $G$ if $F,QF$ have one position moment and are graph approximable with that moment. Indeed $TQ=k d_*T$ on such tests by charge intertwining and approximation, and $d_*^2=d^2=1/2$. One can take a common full-measure set by separability of the weighted graph space. We will use
$$
                \|kT u\|\le C k\|\langle X\rangle u\|.
 \tag{1}
$$
Throughout Sections 2–3 take ordinary incoming degrees at least three. All estimates on a single source allow degrees at least two to cover multiplication by $d$.

## 2. Removing the cutoff derivative

In the [labeled Jacobi convention of (6)](BFSS-Three-Color-Source.md#3-three-free-constituents-and-the-source-on-a-labeled-pair) put
$$
 U_i=(\Gamma_k^* f)(c_i)\widehat\otimes\tau(y_i),\quad
 \chi_i=\zeta(|y_i|/|c_i|),\quad
 V=3^{-1/2}\sum_i(1-\chi_i)U_i,\quad
 g=3^{-1/2}\sum_i[D_3,\chi_i]U_i .
$$
Here $D_3$ is the free three-particle charge and $\tau$ includes its normalized internal coefficient. Away from the common origin $D_3 V-kVd=-g$ by the free tail equation. Take $F=I_3 V$ with the [unequal-separation lift](BFSS-Unequal-Separations.md#theorem-1-third-order-decay-in-the-minimum-separation), cut away from bounded minimum separation. Thus the modified source is
$$
           G-I_3g+(QI_3-I_3D_3)V .
 \tag{2}
$$
Use a smooth cutoff of $V$ near the origin inside the zero region of $I_3$ whenever needed.

On dyadic shells of radius $R\ge1$ put $s=kR$. The radius in the lifted norms is comparable to the center radius. Each summand of $V$ has $|y_i|\asymp R$, $|c_i|\lesssim R$. Through five derivatives its norm is bounded by
$$
           C k^{7/2} m(s),\qquad
           m(s)=\begin{cases}s^2&s\le1,\\s^{-4}&s>1.\end{cases}
 \tag{3}
$$
Indeed the binary extension on that ball costs $Ck^{-1}s^{9/2+2}$ below one by Taylor orthogonality, and $Ck^{-1}s^{1/2}$ above by the [annular wave estimate](BFSS-On-Shell.md#2-bounds-on-spherical-waves-and-the-source). Each derivative costs at most $C(R^{-1}+k)$ by the same estimates. The $y_i$ factor costs $R^{-9/2}$. Inserting the weight $\langle d_{\min}\rangle^{-3}$ for minimum pair separation gains $R^{-3}$ even at a different collision. At fixed $c_i$ each other difference is a nonzero scalar multiple of $y_i$ plus a translation, so its inverse sixth power integrates to at most $C R^3$ on this ball. Apply the coefficient estimates of the unequal-separation lift, or localize its input on enlarged shells. Thus the last term of (2) after (1) costs at most
$$
         C k^{13/2}\sum_{s\ge k} s^{-2}m(s)
                  =O(k^{13/2}(1+|\log k|)).
$$
These same bounds and the charge identity give the weighted graph approximation for $F$ by truncation at infinity. On the support of $g$, all distances are comparable with $R$. Its norm and its first four derivative norms are bounded by (3) times $C/R$. Replacing $I_3g$ by the scalar lift $J_3g$ therefore costs $O(k^{11/2})$ after (1).

We detail the rate in matching $J_3g$ to the physical leading cutoff source $G_{\rm edge}$ of [equation (4)](BFSS-Three-Color-Source.md#2-which-parts-of-the-source-reach-other-channels). On a shell their difference is bounded by
$$
    C k^{7/2}R^{-1} R^{-3/2}
       \begin{cases}s^2&s\le1,\\1+s&s>1.\end{cases}
 \tag{4}
$$
Here are details refining [the slice comparison](BFSS-Three-Color-Source.md#4-matching-the-two-descriptions-of-the-same-separated-tube). First the internal tail replacement has shell error $O(R^{-6})$ in place of $R^{-9/2}$, so already gains $R^{-3/2}$. For the remaining products rescale the physical coordinates by $1/R$. On the fixed separated shape set the displacement parameter of the normal variables is $h=R^{-3/2}$. Taylor expansion of the smooth slice maps gives center shifts $O(h^2 |t|^2)$, rescaled oscillator shifts from the linear transverse projection $O(h |t|^2)$ and density and spin changes $O(h(1+|t|)^C)$, where $t$ lists the unit oscillator coordinates. The linear change identifies the two ground products with the same phase by the cited comparison. The internal radial Clifford symbol changes by $O(h|t|)$ there. These estimates hold on $h|t|$ sufficiently small. Along the interpolation of fast coordinates the normal length stays comparable to $|t|$ by uniform invertibility of the linear projection. The Gaussian factors and first derivatives therefore absorb every displayed polynomial. The complementary normal tails cost arbitrary powers by oscillator moments in the two charts, using a slightly enlarged separated shape set. In the scaled center variables the wave divided by $k^{7/2}$ and its first derivative are bounded pointwise by $Cs^2$ below one and $C(1+s)$ above one by Fourier integration. The scaled shell volume factor $R^9$ cancels the tail power $R^{-9}$, and the cutoff derivative contributes $R^{-1}$. This proves (4), enlarging constants on bounded shells where the lifts are cut. Multiplying by $kR$ and summing gives $O(k^6)$ since $s^{1/2}$ and $s^{-1/2}$ are summable at their respective ends.

## 3. Suppression of the complementary fast space

By the [residual bounds](BFSS-Three-Color-Lift.md#proposition-2-residual-and-local-pairing-estimates) and the cutoff formula, after removing $G_{\rm edge}$ the shell bounds for the remaining parts of $G$ are
$$
 \begin{array}{c|c}
 \text{part}&\text{norm bound}\\ \hline
 \text{fast complement}&C k^{9/2} m_1(s)\\
 \text{projected part and other errors}&C k^{9/2}R^{-1/2} m_1(s)
 \end{array}
 \qquad
 m_1(s)=\begin{cases}s&s\le1,\\s^{-2}&s>1.\end{cases}
$$
Indeed multiply (3) without its internal tail factor by $R^{-11/2}$ and allow three derivatives with the factors $R^j$ of the coefficient estimates. These cost a factor $(1+s)^3$. The projected decay is $R^{-6}$ and the cutoff remainder gains $13/20$. Compact terms satisfy the second bound. Consequently the second row after (1) sums to $O(k^5)$.

For the first row take the adjoint of $kT$ on a unit angular test. Its local norm on an enlarged tube shell is $O(kR)$ by (1). Its local charge there costs $O(k^2R)$ by intertwining. Cut off to the enlarged tube with derivative $O(1/R)$, using a margin around the source. The [uniform projection estimate](BFSS-Uniform-Projection.md#theorem-1-uniform-projection) with separation comparable to $R$ bounds the fast complement of this localized adjoint by
$$
           C kR\, R^{-1/2}(k+R^{-1}).
$$
The localized adjoint is in the charge domain by the distributional identity and local graph closure. Use the same testing charge and moving section as in the lift. Full-fiber orthogonality is legitimate before the normal cutoff, whose omitted tails have arbitrary inverse powers. Thus the first row costs at most $C k^6\sum_s m_1(s)(s^{1/2}+s^{-1/2})=O(k^6)$, with bounded radii treated by (1). This proves $\|(S-1)_{\cdot,12}P_{\ge3}\|=O(k^5)$.

## 4. Recovering the omitted degrees

Put $M=B^*B$. It commutes with rotations and the incoming charges by the exact particle symmetries. The two normalized spin traces of its kernel obey
$$
          (1-x)^4 F_+=(1+x)^4 F_- ,
$$
by [the two-trace identity](BFSS-All-Size-Amplitude.md#2-proof-inputs-and-angular-recovery). Both traces compressed to degrees at least three have norm $O(k^{10})$ by Section 3. They are zonal, so the missing pieces are polynomials of degrees at most two. On such pairs the displayed relation has injective difference map by coprimality. Its inverse on the finite-dimensional image is bounded and smooth kernel multipliers are bounded on operators as in the cited recovery argument. Hence both full traces and then $M$ have norm $O(k^{10})$. Taking square roots proves the assertion. The continuous representative of $1-S_{12}^*S_{12}$ gives the stated extension by unitarity and continuity. $\square$

[Finite checks](checks/check_bfss_breakup_bound.py) verify the shell powers and low-degree recovery. They do not certify the analytic estimates.

## 5. A further gain from the internal width

### Theorem 2. An exponent from the threshold transform

Let $\gamma>0$ be any exponent in [the threshold transform estimate (1)](BFSS-Threshold-Transform.md#theorem-1-norm-comparison-on-all-open-channels) at size three. Then
$$
        \boxed{\displaystyle
          \|B(k)\|\le C k^{5+\delta},\qquad
                  \delta=\min(\gamma,3/20).}
$$
The probability exponent is consequently $10+2\delta$. The proof uses the triple output specifically.

**Proof.** Take incoming degrees at least four, leaving degrees at least three for every source. Only the projected interior residual and the additional cutoff errors in Section 3 require improvement. The latter already gain $13/20$ over the first row, so (1) gives $O(k^{5+3/20})$. For the projected interior part use the [internal shell estimate (15)](BFSS-Three-Color-Lift.md#6-one-physical-dilation-and-the-unexpanded-residual). With $W\asymp\langle Y\rangle$ dyadic, $1\le W\lesssim R$, the coefficient at derivative order $j$ costs $C R^{j-6} W^{-3/20}$. Indeed at weight six the internal exponent is $6-1-13/20-9/2=-3/20$, and later terms have the matching ratio $W/R$. Thus this physical source piece has norm bounded by
$$
           C k^5 W^{-3/20}
               \begin{cases}s^{3/2}&s\le1,\\s^{-5/2}&s>1 .\end{cases}
 \tag{5}
$$
The extra small-radius power comes from the additional incoming degree. One may retain the same bound with any fixed number of external oscillator moments, since this is on the moving fast line.

Write $T_3$ for the triple output of $T$. On the piece in (5) replace $k T_3$ by the free restriction $\Gamma_1\mathsf U_{1/k}^*J_3^*$ by the cited estimate. The error costs $C k^\gamma(1+s)$ times (5), summable in both shell indices. The part where the physical external normal has length greater than $W$ is negligible at the desired order even with (1), gaining $C_M(\sqrt R W)^{-M}$ by the oscillator moments. One may discard that part before the replacement.

For the remaining input, the support after $J_3^*$ has at least one pair distance bounded by $C W$. Indeed the physical tuple lies within $C W$ of the repeated-eigenvalue tuple obtained by dropping $Y$ and the external normal. In the singleton chart its distance to this same tuple bounds the minimum singleton separation up to a constant. To see this, on the repeated two-dimensional eigenspace with joint eigenvalue $x$, project onto the three singleton color lines. At least two lines have projection weight bounded below by a fixed positive number, since the weights sum to two and each is at most one. On these two lines the singleton positions differ from $x$ by at most $C W+C|z_3|$ by the squared norm of the diagonal difference acting on that eigenspace. Here $z_3$ is the singleton normal. Absorb $C|z_3|$ using the sufficiently small tube opening compared with the minimum distance. The argument works for every fiber point contributing to the adjoint. Split the support measurably according to one such pair.

In scaled coordinates the corresponding relative nine-vector $y$ is supported in $|y|\le C k W$. The restriction to the unit sphere from such functions has norm at most $C(kW)^{9/2}$. In fact Fourier transform in the other nine variables first. Disintegrate the sphere over the unit ball of those momenta $\xi$, with remaining area factor $(1-|\xi|^2)^{7/2}d\xi\,d\Omega_8$. Apply Cauchy–Schwarz in $y$ using its support volume, followed by Plancherel in the other variables. This bound costs no power of $s$. For $kW>1$ use the physical estimate (1) directly instead of replacing the transform. The dyadic sums are controlled by
$$
 \sum_{W\le1/k} W^{-3/20}(kW)^{9/2}
       +\sum_{W>1/k} W^{-3/20} \le C k^{3/20},
$$
allowing the additional factor $s$ in the second sum since both rows of (5) remain summable with it. This gives the claimed high-input bound. Recovery in Section 4 now involves polynomials of degree at most three, still strictly below four. This proves the assertion. $\square$

## 6. Testing across the internal continuum

### Theorem 3. A rate independent of the threshold transform power

At size three, uniformly on the whole incoming angular space,
$$
        \|B(k)\|\le C k^6\sqrt{1+|\log k|},\qquad
        \|1-S_{12}^*S_{12}\|\le C k^{12}(1+|\log k|).
$$
We use the charge square of OpenAI Proposition 2.1 and the internal zero line as above. The argument controls the orthogonal internal continuum even when the scaled separation tends to zero.

**Sharp shell indices.** In the [lift recursion](BFSS-Three-Color-Lift.md#4-formal-recursion-with-two-different-complementary-spaces) one may take all four $\delta_j=3/2$ in (3). Indeed before changing center variables the projected input at $j=3,4,5$ belongs inductively to $\mathcal B_{j-5/2}$. We need the inverse to take shell norm $W^{-1-a}$ to $W^{-a}$ at $a=6-j$. Split into dyadic inputs at $W'$ and subtract their zero-state projections separately. Apply [the weighted inverse (5)](BFSS-Weighted-Charge.md#theorem-1-exact-exterior-bound-fredholm-criterion-and-index) at $a\pm1/4$. The subtractions are bounded in the input norms since $w^{1+a+1/4}\Phi$ is square integrable. The output on $W$ is bounded by
$$
 C W^{-a}\min(W/W',W'/W)^{1/4}.
$$
Summation gives the endpoint shell estimate, with convergence also in the unweighted inverse construction. The local word proof in Section 2 of the lift only requires the shell estimate and the stated bound on the equation. The subsequent center changes preserve the indices since they add at least two units of weight without internal growth. In particular the new $U_2$ is proportional to $\Phi$. This proves the sharpening. The estimates for the full residual are unchanged. For its projection the second exponent in (15) becomes $\lambda-7$, and the additional edge errors in Section 7 of the lift cost weight seven.

**The component on the internal state.** For the uncut lift write $Z_v^\circ=Q_v T-T D_v$ with $T$ here denoting the differential lift. Set
$$
 b_v=[L^*Z_v^\circ]_6,\qquad a_v=\Phi^* b_v .
$$
These have order at most three. We claim
$$
                       a_v=[D_v,X]
 \tag{6}
$$
for one weight-five operator of order at most three. In fact
$H T-T h=Q_v Z_v^\circ+Z_v^\circ D_v$ for every unit label. Apply the **same** moving $L^*$ and then $\Phi^*$ and compare weight seven. The complement of $Z_v^\circ$ starts at six and could enter at seven via the section derivative or the order-one potential. Here one must first eliminate that complement. By [the fast step (9)](BFSS-Three-Color-Lift.md#4-formal-recursion-with-two-different-complementary-spaces) at six, add $(1-P_L)V_{13/2}$ formally. Indeed the comparison at weight $11/2$ gives independence of $e_v^0[Z_v^\circ]_6$. This addition changes neither $b_v$ nor the physical test used below. The remaining complement starts at $13/2$, and contraction against $L$ costs at least one further weight by item 4 of the moving section calculation. On the line only $q_v,D_v$ occur through weight one. The $q_v$ term on the projected weight-seven coefficient pairs to zero by cutoff integration, since that coefficient has shell norm $O(1)$ by the sharpened count (the added fast term enters the projection only later). Thus $\{D_v,a_v\}=M$ is independent of the unit label.

Now $[D_v,M]+[a_v,h]=0$. Apply [the shell division argument](BFSS-Exterior-Charges.md#4-a-polynomial-test-on-the-energy-shell) exactly as in [the lift, Section 5](BFSS-Three-Color-Lift.md#5-removing-the-slow-charge-defects-and-the-third-derivative). The weight of $M$ is seven, its order at most four, and the identity has weight eight below the contact dimension nine. The degree-eight obstruction forces zero on shell. Division gives $M=[h,X]$ with the indicated order and weight. The remainder in (6) commutes with $h$ and vanishes by the same Fourier argument at weight eight. No rotational invariance of the chosen section is needed.

**Physical estimate.** Resume the notation of Section 1. Use degrees at least four as in Theorem 2. For a source coefficient bounded in fiber norm by $C R^{j-m}$ at derivative order $j\le l$, the shell cost after (1) is bounded by
$$
 C k^{-1} R^{-m} s\, A_l(s),\qquad
 A_l(s)=
 \begin{cases}s^{15/2}&s\le1,\\s^{1/2+l}&s>1.\end{cases}
 \tag{7}
$$
This follows from the binary annular estimate with three vanishing Taylor degrees. Use the same rule with any extra shell factors retained. Bounded radial transitions cost $O(k^{15/2})$. In Section 2 the replacement of $I_3 g$ by $J_3 g$ actually gains $R^{-3/2}$ on separated shells by [table (13)](BFSS-Unequal-Separations.md#7-eliminating-the-fast-output), since there are no internal blocks and the initial section is the singleton product. Thus it costs $O(k^6)$ by (3) with small-$s$ exponent three and the extra $R^{-1}$ for $g$. The other estimates (4) and Section 3 for the fast complement already suffice.

In the physical binary tube subtract the comparison wave $I X\Gamma_k^*$ with $X$ smoothly cut near zero. Its source subtracts $I a_{v_0}\Gamma_k^*+Z X\Gamma_k^*$ away from that transition by (6), with $Z=QI-ID$. These operations are allowed by Section 1. At infinity even the wave has one moment by the order-three weight-five bound and the lift estimates, and its charge follows from the source identity. In detail, after factoring $R^j$ at order $j$, the cut $I$ minus its cut $L\Phi$ term costs $O(R^{-3/2})$ by the sharpened (3) of the lift, including the harmless logarithm at index six. Thus the two errors from using just the cut $L\Phi a_{v_0}$ cost (7) with $(m,l)=(15/2,5),(21/2,6)$ respectively. For the second use the full source bound at weight $11/2$. Both sums are $O(k^6)$ or smaller, even when dominated by the bounded end. Derivatives on coefficients in these compositions obey the same counts by homogeneity.

The projected remainder beyond six has fiber norm after removing $R^j$ bounded by $C R^{-7}\sqrt{1+\log R}$ by the new exponent $\lambda-7$ and integer parity. Use (7) with $(7,3)$ and this logarithmic factor. It remains to test the cut section times
$$
                       b=b_{v_0}-\Phi a_{v_0}.
$$
This coefficient is orthogonal to $\Phi$ over the **whole** internal space and has shell norm $C R^{j-6} W^{-1}$. Apply the adjoint localization of Section 3 with the actual tube cutoffs included. If $\eta$ is the moving section projection of that localized adjoint, extended by zero, [uniform projection (1)](BFSS-Uniform-Projection.md#theorem-1-uniform-projection) gives
$$
       \|q_{v_0}\eta\|\le\|(q_{v_0}+D_{v_0})\eta\|
                      \le C kR(k+R^{-1}).
$$
The first inequality uses graded anticommutation. Apply [dual Hardy](BFSS-Point-Gap.md#2-a-dual-hardy-estimate) in the internal variables to $b$ truncated at $W\le C R$ beyond the support of $\eta$, after removing the truncation's projection onto $\Phi$. The removed projection costs $O(R^{j-6}R^{-11/2})$ by full orthogonality and the two shell bounds on the omitted tail. The weighted norm of the truncated coefficient costs $C R^{j-6}\sqrt{1+\log R}$, also after subtraction. Hence the main estimate is (7) with $(7,3)$ multiplied by $(1+s)\sqrt{1+\log R}$. The powers of $s$ after factoring $k^6$ are $3/2$ at zero and $-3/2$ at infinity. Summing and using Section 4 with degree-three polynomials proves the theorem. $\square$
