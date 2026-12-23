# The massless four-point threshold operator at every finite BFSS size

We determine the leading low-energy two-to-two scattering operator of the undeformed physical matrix systems, **including changes of the two longitudinal momenta**. At the same time we determine the absolute coefficient of every binary tail of every normalized zero state. The induction uses three contributions from the exact dynamics: a local exterior term, propagation through a triple of separated centers and the zero eigenprojection of the total system. Spin symmetry and the order of the local differential operators constrain how these three terms can add.

## 1. Statement and normalizations

Use coupling one and the [ordered-label measure](BFSS-Binary-Collisions.md#1-labels-phases-and-normalization) at any fixed total longitudinal momentum $N\ge2$. Put $\bar m=N-m$ and use relative momentum $ke$ in the incoming Jacobi coordinate
$$
c=\sqrt{\mu_m}(x_m-x_{\bar m}),\qquad
\mu_m=m\bar m/N,\qquad e\in S^8,\qquad E=k^2/2 .
$$
Use $n,e'$ for the outgoing label and direction. Write $x=e'\cdot e$ and
$$
\begin{split}
p&=\sqrt{m\bar m n\bar n},\qquad \alpha=2p/N,\\
T_{nm}(x)&=(m\bar n+\bar m n-2p x)/N,\\
U_{nm}(x)&=(mn+\bar m\bar n+2p x)/N .
\end{split}
\tag{1}
$$
Thus $T+U=N$. The two real zeros are on or outside opposite endpoints of the sphere interval. In formulas with one pair of subscripts in force we omit them on $T,U$. Let $\Omega=|S^8|=32\pi^4/105$ and $\kappa^2=16\pi^5$ in these units.

### Theorem 1. All binary splitting coefficients and all massless pair amplitudes

Starting with the unit size-one state, one can choose the phase of the unique normalized zero state at each size so that the coefficients (1) of [the binary collision calculation](BFSS-Binary-Collisions.md#1-labels-phases-and-normalization) are
$$
\boxed{\displaystyle b_{ab}=\sqrt{3780}\,(a+b)^{1/4}(ab)^{3/4}
                      \qquad(a,b\ge1).}
\tag{2}
$$
In the full-sphere norm of [the bound-state expansion](BFSS-Binary-Tails.md#theorem-1-expansion-in-the-physical-norm), divide by $\sqrt{1+\mathbf 1_{\{a=b\}}}$ for the coefficient of an unordered pair. These two normalizations agree on the physical state.

For each fixed $N$, let $S_N^{(2)}(k)$ denote the massless two-particle compression of the relative collision operator. In these phases, in operator norm on the **whole** angular and label space,
$$
\boxed{\begin{split}
 S_N^{(2)}(k)&=1+i k^9\mathcal K_N+o_{\rm op}(k^9),\\
 (\mathcal K_N)_{nm}(e',e)
   &=\frac{\kappa^2}{4(2\pi)^9}\frac{p^{7/2}}{N^{3/2}}\,
       \frac{L(e')L(e)^*}{T_{nm}(x)U_{nm}(x)} .
\end{split}}
\tag{3}
$$
Here $L$ is the [sixteen-generator spin rotation](BFSS-Supersymmetric-Scattering.md#5-untwisting-the-clifford-action-and-exchange), and the kernel acts by $\tfrac12\sum_{m=1}^{N-1}\int d\Omega(e)$ on $f_{\bar m}(-e)=\Pi f_m(e)$. All entries, including the forward poles, are integrable in each angular variable. The continuum representatives are used for small positive $k$. The operator $\mathcal K_N$ is self-adjoint. The probability of leaving this two-particle subspace is $o(k^9)$ uniformly on unit inputs, with no assumption that the compression is unitary.

The matrix in (3) agrees on every indicated momentum assignment with the [Einstein four-graviton element and its unique 32-charge continuation](BFSS-Einstein-Tree.md#theorem-1-matching-with-absolute-normalization) in the discrete longitudinal normalization, as computed in Section 7. All limits in this theorem take $k\downarrow0$ at fixed $N$. In particular the error bound is not assumed uniform in the number or sizes of blocks.

## 2. Proof inputs and angular recovery

The normalized zero states are those of [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*, Theorem 1.1 and Proposition 2.5](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). Use the common microscopic polarization and fast phases of [the binary collision convention](BFSS-Binary-Collisions.md#1-labels-phases-and-normalization). Their [all-size binary expansion](BFSS-Binary-Tails.md#theorem-1-expansion-in-the-physical-norm) gives a priori unknown complex coefficients with a higher moment on the remainder. For the scattering calculation we use the [reduction through ordinary degree two](BFSS-Binary-Collisions.md#theorem-1-three-sources-of-the-threshold-coefficient), including its operator-norm errors. In particular the local terms in that theorem occur only within a single unordered list. Their derivative bound follows from [comparing the square with the scalar center kinetic energy](BFSS-Three-Color-Lift.md#5-removing-the-slow-charge-defects-and-the-third-derivative), for all sizes by [the composite lift](BFSS-Composite-Lifts.md#theorem-1-two-block-lift).

Take any ordered entry of $S_N^{(2)}-1$ in the extension by zero off the constrained space. By [the pair charge identities](BFSS-Particle-Space.md#5-matrix-valued-two-particle-partial-waves), it has distribution kernel $L(e')L(e)^* s(x)$ with a scalar zonal kernel $s$. Use the ordinary and parity traces of this entry, normalized by 256, denoted $F_+,F_-$. As in [the two-trace calculation](BFSS-Three-Color-Amplitude.md#2-two-traces-and-a-bounded-recovery-operation),
$$
F_\pm(x)=\frac{(1\pm x)^4}{16}s(x),\qquad
(1-x)^4 F_+=(1+x)^4 F_-,
\qquad
s=\frac{16(F_++F_-)}{(1+x)^4+(1-x)^4}.
\tag{4}
$$
Smooth kernel multipliers here act boundedly on operators by Fourier inversion of compactly supported extensions. The traces are bounded maps on operators. The identities are exact at every sufficiently small positive $k$ by continuity.

We will repeatedly use the following consequence. If after rescaling the two traces on ordinary degrees at least two converge in operator norm to the compression of a fixed zonal pair, the full rescaled traces converge to this pair plus polynomials of degree at most one. The sum must satisfy (4). Indeed scalar rotation-invariant operators are diagonal in ordinary harmonics and the omitted scalar kernels are precisely these polynomials. The map
$$
(F_+,F_-)\longmapsto(1-x)^4 F_+-(1+x)^4 F_-
$$
is injective on such polynomial pairs since the fourth powers are relatively prime. It has a bounded inverse on its finite-dimensional image. This proves recovery by applying the map to the unknown polynomial differences. The last formula in (4) then gives convergence of the entire spin entry, including the missing harmonics.

In applying the binary reduction we may average its terms over rotations. This preserves their properties, since the exact left side is invariant, the error is in operator norm, and ordinary harmonic compression commutes with rotations. It is convenient because a particular exterior lift was constructed with a chosen test spinor.

## 3. Elimination of all lower powers, including an equal pair

By the [local Fourier calculation](BFSS-Three-Color-Amplitude.md#3-how-much-freedom-the-local-terms-have), a **forward** local matrix at weight $j=6,\ldots,10$, corresponding to order $k^{j-1}$, has the following properties. Before restriction to the unit sphere it is polynomial of degree at most five in the average momentum $a=(p'+p_{\rm in})/2$ at nonzero transfer $q=p'-p_{\rm in}$. Its joint homogeneous degree in $(q,a)$ is $j-8$, up to the finite-part logarithms at weights nine and ten. At weight six the polynomial degree is at most four. The scalar traces for $j=6,7,8,9$ have the form
$$
\frac{P_2(x)}{(1-x)^{(12-j)/2}},
\tag{5}
$$
and for $j=10$ the form $P_2(x)/(1-x)+P_1(x)\log(1-x)$. Here $P_d$ denotes any polynomial of degree at most $d$. These counts use only the nine center dimensions, the total derivative bound, and angular charge factors in the local pairing. They apply verbatim to each ordered forward term. The reflected term comes from complementing one of the labels and applying exchange in that leg. For an unequal diagonal pair choose the smaller label on both sides; there is only a forward term. For an equal pair both forward and reflected terms can occur in the same entry. For distinct unordered lists there is no local kernel.

**Order $k^5$.** The full limit after division by $k^5$ exists by the first line of [the binary reduction (3)](BFSS-Binary-Collisions.md#theorem-1-three-sources-of-the-threshold-coefficient). Its exact shell charge relation holds on the full spin matrix. For an equal pair we need to separate the two ends before using the polynomial test. Call the unreflected matrix $M(p',p_{\rm in})$. It is homogeneous of degree $-2$ and there is no logarithm. Extend the on-shell identity from the unit sphere to arbitrary common momentum length by this homogeneity. The defect
$$
D_v(p')M-MD_v(p_{\rm in})
$$
on $a\cdot q=0$ is smooth in $q$ near zero for each fixed $a\ne0$, since the reflected defect there is at nonzero transfer. With $q$ along a ray in $a^\perp$, every term of the forward defect is a strictly negative power of $|q|$: the joint degree is $-1$ and the powers of $a$ are nonnegative. It must vanish identically. The same reasoning applies without a reflected term. Thus $M$ itself intertwines all sixteen charges on shell. For fixed $q\ne0$ its polynomial degree in $a$ is less than eight, so [the eight-plane test](BFSS-Exterior-Charges.md#4-a-polynomial-test-on-the-energy-shell) gives zero. The reflected part vanishes by exchange. The kernels are locally integrable by the local Fourier calculation, excluding any extra diagonal distribution.

**Orders $k^6,k^7,k^8$.** Apply the recovery after (4) successively, using the compression to degrees at least two. After each vanishing limit the earlier coefficient on this compression vanishes as an operator, permitting the next rescaling. At weights seven and nine the strictly half-integral powers at each endpoint in (5) separate from terms analytic there. In the second identity of (4) their numerator polynomials must satisfy the identity separately, since a nonzero polynomial times a strictly half-integral power has no analytic extension there. Relatively prime fourth powers and numerator degrees at most two force zero. The missing polynomials then vanish as well.

At weight eight for an unequal pair, clear the single denominator $(1-x)^2$. The missing polynomials give numerator degree at most three, so (4) gives zero. For an equal pair the scalar $s$ is even. It is rational on the open interval, with a possible pole of order one or two at $x=1$ and the same bound at $-1$. This follows by the first two trace expressions of (4), using $F_+$ near one and $F_-$ near minus one. We exclude either pole by the following full spin argument.

### Lemma 2. A positive angular power forbidden at joint degree zero

Let a covariant spin kernel on the unit sphere have the form $L(e')L(e)^*s(x)$ with the scalar behavior just described. Suppose it differs from the sum of a forward term of joint degree zero, polynomial in mean momentum at nonzero transfer, and its exchange reflection, by a smooth kernel. Then $s$ has no pole at $x=1$.

**Proof.** Work at fixed unit mean momentum $a$ and $q=2z\nu$ with $z>0$ and $\nu$ a unit vector perpendicular to $a$. Normalize $p'=a+z\nu,\ p_{\rm in}=a-z\nu$ to the unit sphere by their common length. Then $x=(1-z^2)/(1+z^2)$. The forward term is unchanged by this normalization and has only **nonpositive** powers of $z$, by its mean-momentum polynomial and joint degree. Its reflection and the smooth remainder are smooth functions of $z\nu$ at zero.

Suppose the pole has order $j=1$ or $2$. Put $r=2j+1$, so $r=3$ or $5$. The spin lift of the relative orthogonal matrix has Clifford degree $2r$ component
$$
\frac{z^r}{(1+z^2)^4}\,C_r(\nu),
$$
where $C_r$ is the $r$-th exterior power of the skew form corresponding to $\gamma(\nu)\gamma(a)$ divided by $r!$, with a fixed orientation convention. This follows by expanding [the eight commuting bivectors](BFSS-Exterior-Charges.md#4-a-polynomial-test-on-the-energy-shell). The identity is on the full spin module, where all Clifford grades are independent. Its product with the scalar $s$ in this grade therefore has a first nonzero term equal to a nonzero constant times $z C_r(\nu)$.

For $r=3$ the angular function $C_3$ has a nonzero degree-three harmonic. Otherwise its homogeneous cubic polynomial in $\nu$ would be divisible by $\nu\cdot\nu$. Take a nonzero complex null vector $\nu$ perpendicular to the real $a$. The complex matrix $\gamma(\nu)$ has rank eight: its square is zero and its anticommutator with $\gamma(\overline\nu)$ is an invertible scalar, so its image equals its kernel. Thus the skew matrix $\gamma(\nu)\gamma(a)$ has rank eight, with nonzero third exterior power as a two-form. This contradicts divisibility. For $r=5$ the same conclusion follows since on real unit $\nu$ the skew matrix is an orthogonal complex structure, and the fifth divided exterior power is the Hodge dual of the third up to a constant sign. The sign is fixed by connectedness; the identity follows in an orthonormal complex frame.

The term proportional to $z$ in a smooth function of $z\nu$ can only be linear in $\nu$. The forward expansion has no positive power at all. Projecting to this Clifford grade and angular degree three contradicts the nonzero coefficient just obtained. $\square$

The smooth remainder required by the lemma is automatic for the limit at weight eight. Its difference from the averaged local matrices has zero compression to ordinary degrees at least two by the operator convergence in (3) and recovery. It is rotation invariant. The portion of its domain or range in degrees zero and one is finite dimensional, and its rotation types meet only finitely many ordinary orbital degrees on the other side. Indeed for a fixed irreducible type $V$, possible degrees are among the constituents of $V\otimes\mathcal S^*$ by reciprocity. Thus both cross terms and the low block have smooth kernels. There is no logarithm in the forward matrix at weight eight. Lemma 2 excludes the forward pole, and evenness excludes the reflected one. Consequently both traces are regular at both ends and reduce to polynomials of degree at most one by (5) with the reflected terms and the missing polynomials. Equation (4) forces them to vanish. This completes the elimination.

## 4. The only possible leading matrix

Use (3) of the binary reduction once more, now at order $k^9$. For an ordered pair $m,n$, the possible forward or reflected local denominators are precisely those in (1) with a zero at an endpoint. Indeed $T(1)=0$ exactly if $m=n$, and $U(-1)=0$ exactly if $m=\bar n$. For the exchange terms, consider first $l=N-m-n>0$. With $u,v$ of [the constituent formula (5)](BFSS-Binary-Collisions.md#theorem-1-three-sources-of-the-threshold-coefficient),
$$
 v^2=\frac{Nl}{\bar m\bar n},\qquad Q_x=\frac{U(x)}l .
\tag{6}
$$
Hence its two traces are linear polynomials plus a constant divided by $U(x)$. If $m+n>N$ complement both labels and use the same argument. Complementing just one label and reflecting the direction converts $U$ to $T$. Thus every nonlocal denominator in that formula is also one of (1). If a zero is at an endpoint the corresponding transfer has $l=0$ and is absent from the constituent sum.

The kernel term (4) of the binary reduction is polynomial in the traces, of degree two, and the missing harmonics of the recovery add polynomials of degree at most one. The possible logarithms from local terms vanish by applying (4) near each endpoint separately, using analyticity of all other terms there after clearing rational poles. The two logarithmic coefficients have degree at most one and cannot satisfy the fourth-power identity except by vanishing. Consequently each recovered trace has denominator $T U$ with numerator of degree at most four. Relative primality in (4) now gives the full limit
$$
\lim_{k\downarrow0}k^{-9}(S_N^{(2)}(k)-1)_{nm}
     =\frac{C_{nm}}{TU}\,L(e')L(e)^*
\tag{7}
$$
in operator norm, for some complex scalar $C_{nm}$. The two trace numerators are $C_{nm}(1\pm x)^4/16$. All kernel comparisons with ordinary functions are valid on the open interval by distributional equality, and everywhere as locally integrable kernels in area measure. In particular no independent point distribution has been appended to (7).

There are two ways to read $C_{nm}$. One uses any off-interval exchange pole. The other uses the quadratic polynomial at infinity. It is the combination that relates different sizes.

## 5. The quadratic coefficient is a rank-one matrix

Take the ordinary normalized trace in (7). Its coefficient of $x^2$ in polynomial division by $TU$ is $-C_{nm}/(16\alpha^2)$ since the leading denominator term is $-\alpha^2 x^2$. The local term $P_2/(1\mp x)$ and each exchange term have at most a linear polynomial part. The missing scalar kernel from recovery is also at most linear. Thus the entire quadratic coefficient comes from the [total zero-state term (4)](BFSS-Binary-Collisions.md#theorem-1-three-sources-of-the-threshold-coefficient). Its trace is
$$
 -4\pi i B_*^2 b_{n\bar n}\overline{b_{m\bar m}}
                  \frac{9x^2-1}{8\cdot256\,\Omega},
\qquad B_*=\frac{\Omega}{18(2\pi)^{9/2}}.
$$
Here the angular factor is the trace of $Y(e')Y(e)^*$ in the common singlet convention. Therefore
$$
\boxed{\displaystyle
C_{nm}=\frac{i\pi\Omega\,\alpha^2}{1152(2\pi)^9}
                   b_{n\bar n}\overline{b_{m\bar m}} .}
\tag{8}
$$
This statement concerns the scalar numerator after restoring the charge factors, with the displayed kinematic multiplier. The underlying outer product follows from one normalizable state in the total kernel. If an entry has no off-interval pole, (8) will still determine it from the other entries.

## 6. Induction in longitudinal momentum

At $N=2$ the [absolute normalization](BFSS-Bound-State-Tail.md#theorem-1-absolute-tail-and-sharp-moment) gives $|b_{11}|^2=2\cdot1890\sqrt2$. Fix the phase to make $b_{11}$ positive. The [two-body threshold theorem](BFSS-Threshold-Amplitude.md#theorem-1-the-threshold-collision-operator) is (3) at this size, since the ordered label measure is $1/2$ times area and its kernel doubles the full-sphere kernel there.

Suppose (2) is known below size $N\ge3$, with the phases already fixed. Take **incoming label $m=1$** and outgoing $1\le n\le N/2$. Then $l=N-1-n>0$, including the case $n=N/2$. For clarity the next calculation holds for any $m,n$ with $m+n<N$. Only the term with these uncomplemented labels in [the exchange sum (7)](BFSS-Binary-Collisions.md#theorem-1-three-sources-of-the-threshold-coefficient) has the off-interval $U$ pole. The doubly complemented term has negative transferred mass and a singly complemented term uses $T$. This remains true if a complementary **label** equals its original label: the angle is still reflected.

Write $w=\sqrt{mn/(\bar m\bar n)}=-u$, $0<w<1$. The zero of $U$ is
$$
x_*=-\frac{1+w^2}{2w},\qquad
H_{x_*}=\frac{v^2}{2w},\qquad 1+x_*=-\frac{(1-w)^2}{2w}.
$$
Here $H_x$ is the mutual momentum product of the exchanged free wave, as defined in (5) of the binary reduction. Compare the ordinary traces of (7) and [the normalized exchange coefficient (6)](BFSS-Binary-Collisions.md#theorem-1-three-sources-of-the-threshold-coefficient) at this pole. Since $T(x_*)=N$ and $Q_x=U/l$, the coefficients of $1/U$ give
$$
\frac{C_{nm}}{N}\left(\frac{1+x_*}{2}\right)^4
 =
\frac{2\pi i\,\overline{b_{ml}} b_{nl}\,\Omega}
     {162(2\pi)^9 v^9}
 \left(\frac{1-w}{2}\right)^8\frac{9v^4 l}{32w^2}.
$$
In particular
$$
C_{nm}=\frac{i\pi\Omega}{288(2\pi)^9}
               \frac{N l w^2}{v^5}\ \overline{b_{ml}} b_{nl}.
\tag{9}
$$
The ratio of the two angular powers in the preceding equality is $w^4$. These are identities of rational coefficients determined on the real angular interval. No complex-energy scattering continuation is needed.

Both split coefficients on the right are at smaller total sizes $\bar n,\bar m$. By induction they are positive and their product is
$$
3780\,(\bar m\bar n)^{1/4}(mn)^{3/4} l^{3/2}.
$$
Using $v^2=Nl/(\bar m\bar n)$ in (9) gives
$$
 C_{nm}=\frac{i\kappa^2}{4(2\pi)^9}
                   \frac{p^{7/2}}{N^{3/2}},\qquad
 \frac{3780\pi\Omega}{72}=16\pi^5=\kappa^2.
\tag{10}
$$
Compare (8) to find
$$
 b_{n\bar n}\overline{b_{m\bar m}}
   =3780\,N^{1/2}(m\bar m n\bar n)^{3/4}.
\tag{11}
$$
Taking $m=n=1$ proves nonvanishing and gives $|b_{1,N-1}|$. Choose the phase of $\Phi_N$ so that $b_{1,N-1}$ is positive. Taking $m=1$ and every $n$ through $N/2$ gives (2) at this size, including the equal split. Use symmetry for the remaining labels. Now (8) proves (10) for **every** entry, also the equal-split diagonal where a separated constituent pole was unavailable. This completes the simultaneous induction.

The kernel (3) is self-adjoint by (1), symmetry in the two labels and unitarity of $L$. It is bounded at fixed size by angular integration of the endpoint poles. The full [finite-size collision operator is unitary](BFSS-Completeness.md#theorem-1-all-scattering-channels). Consequently the probability of leaving the massless two-particle space is the expectation of $1-S_N^{(2)*}S_N^{(2)}=o_{\rm op}(k^9)$, with the displayed representative of the compression. This proves the scattering and tail statements. $\square$

## 7. The gravitational normalization for arbitrary transfer

In the [light-front particle representation](BFSS-Particle-Space.md#3-the-32-charges), fix total transverse momentum zero, incoming plus labels $(m,\bar m)$ and transverse momenta $\pm\sqrt{\mu_m}\,k e$, outgoing labels $(n,\bar n)$ and momenta $\pm\sqrt{\mu_n}\,k e'$. With mostly plus metric the invariants are
$$
s=N k^2,\qquad t=-k^2 T,\qquad u=-k^2 U .
$$
This follows by $p^-=|p_\perp|^2/(2p^+)$ on each leg. Pick the same circular polarization plane perpendicular to both transverse directions for all four gravitons. The [Einstein reduction and contact calculation](BFSS-Einstein-Tree.md#2-a-circularly-polarized-einstein-tree) gives $\kappa^2 s^3/(tu)$ for this matrix element at these momenta. The orthogonal fermion color change has center weights $(\sqrt m,\sqrt{\bar m})/\sqrt N$ and relative weights $(\sqrt{\bar m},-\sqrt m)/\sqrt N$ on the incoming side, and the corresponding outgoing weights. The total kinematic charge is $\sqrt{2N}\theta_0(v)$ and the dynamical one is $k\theta_r(\gamma(e)v)$ in the incoming frame. Thus in the respective center and relative frames the 32-charge continuation is again the identity on total spin times $L(e')L(e)^*$. For the extreme circular states there is no phase between the two frame choices: the changes are related by a connected real color rotation of determinant one, fixing the two-copy vacuum and top form in the spectator polarization. The same [Clifford uniqueness proof](BFSS-Einstein-Tree.md#3-the-spin-matrix-fixed-by-one-einstein-element) applies.

In the [discrete normalization of the momentum slice](BFSS-Einstein-Tree.md#4-from-the-ordered-amplitude-to-a-collision-operator), four external legs give $1/(4p(2\pi)^9)$. The measure for relative and total momenta has Jacobian $\mu_m^{9/2}$ on one side and $\mu_n^{9/2}$ on the other. The two unitary square roots multiply to $(\mu_m\mu_n)^{9/4}$. The energy density supplies $k^7$; exchange is already included by the half-sum in (2) of the label convention. Therefore the scalar tree kernel is
$$
\frac{i\,(\mu_m\mu_n)^{9/4} k^7}{4p(2\pi)^9}
       \frac{\kappa^2 s^3}{tu}
     =\frac{i k^9\kappa^2}{4(2\pi)^9}
                \frac{p^{7/2}}{N^{3/2}TU},
$$
as asserted. For example at size four, $(1,3)\to(2,2)$ has $p=\sqrt{12}$ and $T U=4-3x^2$. Its ordered scalar coefficient is nonzero and smooth at every physical angle, with a nonzero change of the unordered pair. A transfer-zero potential alone cannot produce this test.

## 8. Total bound-state tail

From [the physical probability law](BFSS-Binary-Tails.md#theorem-1-expansion-in-the-physical-norm), in the fixed trace norm convention,
$$
\boxed{\displaystyle
\lim_{R\to\infty}R^9\Pr_{\Phi_N}(|X|>R)
   =210\sqrt N\sum_{m=1}^{N-1}[m(N-m)]^{3/2} .}
$$
The coefficient of $\log R$ in the truncated ninth moment is nine times this number. The factor $1/2$ in going from ordered to unordered labels also handles the middle split for even $N$. In particular the critical norm moment is exactly $9/2$ at **every** finite size $N\ge2$.

[Checks](checks/check_bfss_all_size_amplitude.py) cover the Clifford harmonic obstruction, all transfer assignments up to a fixed size, the two routes to the residue, the size-four conversion and the tail normalization. The matching calculation uses one Einstein component and its unique charge continuation, with explicitly normalized one-particle states. It gives no estimate of a finite-energy error as $N$ grows.
