# One stress component detects the bottom of the Wilson spectrum

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the proof, source tracing and adversarial review.

## 1. Result and hypotheses

Use any character in [OpenAI's all-character reconstruction][every] of [Final][final], on the very same calibrated Wilson family and extraction. Its [Almanac][almanac] agrees with the designated theory at the selected point. Write $H$ for physical energy, $\Omega$ for the vacuum, and $J$ for the **single degree-four field** given by the time-time entry of the stress tensor, centered in this state. Let $m$ be the infimum of the positive spectrum of $H$. Let $m_J$ be the infimum of the energy support of the vacuum vectors $J(f)\Omega$ over all Schwartz tests $f$. Empty infima are infinity.

**Theorem 1.**
$$
                         m\ \le\ m_J\ \le\ 2m .                    \tag{1}
$$
In particular a vacuum energy threshold $M>0$ for this one field gives a physical gap at least $M/2$ even for continuous spectrum. The coefficient two is sharp, as for the normal-ordered stress tensor of a free massive real scalar. Its nonconstant vacuum term creates two particles, and at equal one-particle momenta $\mathbf p\ne0$ the numerator of the pair coefficient is $-E_{\mathbf p}^2-|\mathbf p|^2+m^2=-2|\mathbf p|^2$. Continuity gives weight in every neighborhood of the two-particle threshold.

The result uses [tempered Wightman fields, locality, the spectral condition and vacuum cyclicity][real], [ordered contour recovery][contour], and [conservation and the separated translation shell law][shell] with [derivative labels][diff] in the **same** state. The [selection certificate][selection] supplies the latter identities in the chosen phase. The signed reflection and reality laws make the time-time entry formally Hermitian on the polynomial domain by the [induced star][star]. OpenAI's [continued stress theorem][force] gives the Minkowski charge and product rule in all these theories. Its [normalization][minkT] leaves the time-time entry unchanged. Section 3 gives a direct passage from the separated shell for more general spatial plateaux. No scattering states, isolated masses or stress cyclicity are assumed. The first inequality follows by centering and vacuum uniqueness, since energy zero forces all momenta to vanish.

For the second inequality we will use a general support result. We use time coordinate $0$, write $k=(k_0,\mathbf k)$, take $U(x)=e^{iP\cdot x}$ with $P_0=H$, and transform distributions in $x$ with phase $e^{ip\cdot x}$. Either spatial Fourier sign gives the same cone. The vacuum expectation inner product is linear in the second argument. The time sign agrees with the [radian spectrum][spectrum] and increasing imaginary times in the contour.

## 2. An asymmetric gap for a causal commutator

**Lemma 2.** Let $A$ be any local field with $A(f)\Omega$ supported in energies at least $M>0$ for all $f$. Let $B$ be a polynomial in compactly smeared local fields. Suppose $\psi$ has joint spectral support in
$$
 0\le k_0\le e-\eta,\qquad |\mathbf k-\mathbf b|\le\eta,
 \qquad |\mathbf b|\le e,\quad 0<\eta<e<M .
$$
Then the Fourier transform of the tempered distribution
$$
 C(x)=\langle\psi,[A(x),B]\Omega\rangle
$$
vanishes in the **entire spatial slab**
$$
                           -M<p_0<M-2e .                         \tag{2}
$$
Only the two vacuum-ordered products are applied to vectors. In particular $\psi$ need not be in the domain of any field.

**Initial supports.** Write $V_+$ for the closed forward cone. In the first term one has $p+k\in V_+$ for some $k$ in the support of $\psi$. Here are details for unbounded fields. Consider
$$
 F(s,x)=\langle\psi,U(s)A(x)B\Omega\rangle .
$$
This is tempered jointly, since $f\mapsto A(f)B\Omega$ is continuous into Hilbert space and $U$ is unitary. Its $s$ frequency lies in the negative of the spectral support of $\psi$. In coordinates $(y,x)=(s+x,x)$ it is
$\langle\psi,A(y)U(-x)B\Omega\rangle$ by translation covariance. The $x$ frequency in these coordinates lies in $V_+$, by moving the smeared adjoint onto a polynomial bra and using the spectral theorem. Approximate any bra by polynomial bras in the original tempered expression and use closedness of the Fourier support condition. Thus for original frequencies $(\sigma,p)$ one has $p-\sigma\in V_+$. The first frequency is in a compact set. Testing in $x$ with Fourier support outside the projected support gives zero for all $s$ by continuity, including $s=0$. For the second term $B A(x)\Omega$ move $B^*$ to a polynomial bra and again approximate. The needed continuity in the bra follows since the norm squared of each smeared word vector is given by a tempered vacuum distribution applied to the adjoint and original test tensors. The second term is supported in $p_0\le-\max(M,|\mathbf p|)$.

It follows that $\widehat C=0$ on the open set
$$
 G=\{p:-\max(M,|\mathbf p|)<p_0<|\mathbf p+\mathbf b|-e\}.
$$

**Analytic completion.** Use the Jost–Lehmann–Dyson envelope theorem in the form of [H. J. Borchers, *Locality and covariance of the spectrum*, Fizika 17 (1985), pp. 290–291, before Definition II.1](https://hrcak.srce.hr/file/477001#page=3). For an order-convex coincidence domain $G$ lying between the sheets of a real two-sheeted hyperboloid, the opposite tubes continue together to the interior of the complement of the union of the complex quadrics
$$
 h(u,\lambda)=\{z:(z-u)^2=\lambda^2\},\qquad
 (p-u)^2<\lambda^2\text{ for all }p\in G ,
$$
with real $u$ and $\lambda\ge0$, using the Minkowski square. See also [Dyson, *Integral Representations of Causal Commutators*](https://doi.org/10.1103/PhysRev.110.1460).

To apply this statement, locality places $\operatorname{supp}C$ inside $|\mathbf x|\le|x_0|+R_B$. Split by a smooth time cutoff into a future part minus a past part supported in translates of the respective closed cones. Their Fourier–Laplace transforms are holomorphic on the whole opposite tubes with tempered distributional boundary values agreeing on $G$. A bounded thickening of the cone only increases growth at large imaginary parts and does not restrict the tubes. This gives the required edge-of-the-wedge problem. The two bounding functions of $G$ are 1-Lipschitz, ordered strictly everywhere since $e<M$, so $G$ is connected and $G=(G+V_+)\cap(G-V_+)$. It lies strictly between the sheets of $h(0,M)$.

For every admissible $h(u,\lambda)$ and all spatial $\mathbf p$,
$$
 u_0-\sqrt{\lambda^2+|\mathbf p-\mathbf u|^2}
     \le-\max(M,|\mathbf p|),\qquad
 u_0+\sqrt{\lambda^2+|\mathbf p-\mathbf u|^2}
     \ge|\mathbf p+\mathbf b|-e .
$$
Send $\mathbf p$ to infinity in every direction and also evaluate the lower branch at $\mathbf p=\mathbf u$. We get
$$
 u_0+|\mathbf u|\le0,\qquad u_0-|\mathbf u+\mathbf b|\ge-e,\qquad
 \lambda\ge M+u_0 .
$$
Hence $-e\le u_0\le0$, $|\mathbf u|\le e$, and the entire upper sheet lies at or above $M+2u_0\ge M-2e$. The lower sheet is at or below $-M$. On a closed subinterval of (2) a distance $d>0$ from the two ends, the product of the two signed distances in energy to these sheets is at most $-d^2$. Thus $(p-u)^2-\lambda^2\le-d^2$. Adding an imaginary vector of Euclidean norm less than $d$ keeps the real part strictly negative. The envelope theorem gives coincidence throughout (2), proving the lemma.

In particular for $e<M/2$ the two ordered products cannot have a commutator near zero frequency, even at large spatial momentum. Neither Lorentz covariance of $A$ nor an invariant-mass assumption on the vacuum vectors is needed for this step.

## 3. From the Euclidean translation shell to a local Wightman charge

For (1) the [ball cutoff condition][reserve] in OpenAI's theorem suffices. In the [translation case][action], $i[Q,B(g)]$ inserts $B(-\partial_0g)$ by [the probe convention][probe]. The [polynomial rule][generate] applies on the common domain. One can therefore go directly to [§4](#4-proof-of-theorem-1) in that setting.

Here we also record the charge formula for a general cutoff satisfying (3.1), under the shell, contour and Wightman hypotheses above. Fix one character. Write $0$ for
`timeAxis` (the last coordinate), $T_{ab}$ for the fields with the *original*
uncentered stress labels $J_{ab}$, and $Y_a B$ for the derivative label. Write
$U(s)=e^{isH}$ for time translations. The contour evaluates Euclidean
time $\tau$ at $z=i\tau$, with imaginary parts increasing from left to
right in a vacuum word. In particular there is no extra sign or Wick factor
in the definition of $T_{00}$ used below.

**Theorem 3.** Let $g\in C_c^\infty(\mathbb R^4)$,
$\varphi\in C_c^\infty(\mathbb R)$ with $\int\varphi=1$, and let
$\chi\in C_c^\infty(\mathbb R^3;\mathbb R)$ equal one on a neighborhood
of the spatial projection of $\operatorname{supp}g$. Suppose
$$
 |t-s|<\operatorname{dist}(y,\operatorname{supp}\nabla\chi)
 \qquad(t\in\operatorname{supp}\varphi,\ (s,y)\in\operatorname{supp}g).
 \tag{3.1}
$$
For every field label $B$, on the common polynomial domain,
$$
 [T_{00}(\varphi\otimes\chi), B(g)]
   =-(Y_0 B)(g)=-i(\partial_0 B)(g)=i B(\partial_0 g).
 \tag{3.2}
$$
This holds in all matrix elements, hence as an equality of endomorphisms
of that domain. No unsmeared field at a sharp time occurs in the theorem.
The same argument applies to $T_{0b}$ and gives $-(Y_b B)(g)$
for every $b$.

In the [selection certificate][selection], `Selection.Certificate.states`,
`.calculus` and `.flux` give smooth symmetric Euclidean kernels off
coincidences, their labeled derivatives and the translation shell in the
chosen phase. [The stress definition][shell] gives the divergence identity on the
original label space and the exact minus sign in `shellGrad`.
[The finite-degree cover][cover] allows any label to be represented
at finite degree. The selected contour satisfies [Region and Opens][contour], and the corresponding field system satisfies
[Wightman.Realizes][real]. We give the partial boundary
argument since `Opens.profile` itself supplies only simultaneous
approach along rays.

### 3.1 Spectral support and identification of the contour

For an ordered word let $W$ denote its jointly tempered vacuum kernel.
Translations act on tests by $f(x)\mapsto f(x-a)$, and the spectral
convention is $e^{+ip\cdot a}$ with nonnegative time frequency
by [the orbit convention][spectrum]. All kernels are invariant under common real
time translation by covariance and vacuum invariance. Thus in coordinates
consisting of one reference time and the successive gaps
$d_j=t_{j+1}-t_j$, the kernel is Lebesgue measure in the reference
time times a unique tempered distribution of the gaps and all spatial
variables. Indeed its derivative in the reference variable vanishes.
Testing with a function of integral one in that variable gives the reduced
distribution, since a Schwartz test with zero integral in that variable
is a derivative of a Schwartz test. This reduction does not restrict a
distribution to a hyperplane.

Use inverse Fourier waves $e^{+i\sum q_j d_j}$. Each gap frequency
$q_j$ is nonnegative on the support of the time Fourier transform.
To see this, translate all tests to the right of cut $j$ by time
$a$. On product tests the resulting scalar is
$\langle v,U(a)w\rangle$, by the field adjoint and covariance identities,
where $v$ is the reversed adjoint prefix on the vacuum and $w$ is the
suffix on the vacuum. By polarization of the diagonal spectral identity
it has only nonnegative frequencies. Testing this assertion in $a$
extends it to every joint Schwartz test by tensor density, since translation
of a Schwartz test costs only polynomial growth in its seminorms. In gap
coordinates the operation shifts just $d_j$ by $a$ in the kernel.
Consequently multiplying its Fourier transform by any smooth compact
frequency cutoff supported in $q_j<0$ gives zero. This proves the
support claim for each cut, including cuts adjacent to the two fields
whose order will change.

For strictly increasing heights $h$, the given analytic kernel at times
$t+ih$, viewed distributionally, is exactly the Fourier continuation
of $W$ with gap multiplier
$$
 \exp\left(-\sum_j(h_{j+1}-h_j)q_j\right).
 \tag{3.3}
$$
Products on the spectral support can always be formed by inserting factors
$\rho(q_j)$, where $\rho$ is smooth, equal to one on $[-1,\infty)$
and zero on $( -\infty,-2]$. Here and below the Fourier inversion
normalizations are those of the real inverse transform.

For completeness fix $h$ and a joint compact smooth test $f$. Pair
the given contour at $t+\zeta h$ with $f(t,\mathbf x)$, for
$\operatorname{Im}\zeta>0$. This is holomorphic by joint continuity,
compact support and Morera's theorem. At $\zeta=a+i\epsilon$ it is the
pairing at $i\epsilon h$ against the real translate of $f$ by $a h$.
The boundary is continuous down to the real line with values the analogous
translates paired with $W$. Indeed for any sequence $\epsilon\downarrow0$
the functionals converge by `Opens.profile` and are equicontinuous on
tests in each fixed compact set by uniform boundedness. The translated
tests converge there as $a$ tends to a fixed real value. The Fourier
expression with multiplier
$\exp(i\zeta\sum_j(h_{j+1}-h_j)q_j)$ has the same holomorphy and
continuous boundary by the support result and Schwartz convergence after
cutoff. Their difference extends by reflection across any real interval
with zero trace, hence vanishes. Taking $\zeta=i$ proves (3.3).
After compact spatial smearing the inverse transform in (3.3) is a smooth
function of all real times, holomorphic for strict complex times, by
exponential damping of all gap frequencies. The given spatially smeared
kernel is continuous, so the identification holds at every strict time
tuple. In particular setting the central field time to zero in these
coordinates is legitimate.

The derivative label in any slot satisfies
$$
 F_{Y_0 B}=i\partial_{z_B} F_B,\qquad
 F_{Y_j B}=\partial_{y_j}F_B\quad(j\text{ spatial}).
 \tag{3.4}
$$
First verify these identities at strictly ordered Euclidean times using
the selected derivative law in the appropriate slot
([derivative_slot][slot]). For the spatial formula
integrate by parts against an arbitrary compact spatial test. Continue
the resulting identities in the time variables by uniqueness on an open
totally real set, equivalently by the one-variable identity theorem in
a product of imaginary intervals followed by connectedness. Passing
to the simultaneous real boundary against compact tests, integrating by
parts before the limit, gives the distribution identities for $W$.
In particular $Y_0 B=i\partial_0 B$ in vacuum words. These identities
also remove any dependence on the chosen finite-degree representative
of $B$.

### 3.2 A boundary at a single adjacent pair

Fix left and right spectator words $L,R$, either possibly empty.
For a fixed $b$, consider the two orders
$$
   L\,T_{0b}\,B\,R\quad(-),\qquad
   L\,B\,T_{0b}\,R\quad(+).
$$
Keep all spatial coordinates labeled by field, independently of order.
Smear the stress coordinate $x$ by $\chi(x)$, the central coordinate
$y$ by any compact smooth test supported in an open set $V$ where
$\chi=1$, and the spectator spatial variables by arbitrary compact
smooth tests. Choose $d>0$ with
$\operatorname{dist}(V,\operatorname{supp}\nabla\chi)>d$.
Denote the resulting functions by $F_-,F_+$. Denote by $G_-,G_+$
the analogous sums with $T_{jb}$ smeared by $\partial_j\chi$ over
spatial $j$. Measuring times from the central field,
write $z=r+is$ for the stress time and $w=v+ih$ for the spectator
times, with
$$
 h^L_1<\cdots<h^L_\ell<0<h^R_1<\cdots<h^R_m .
$$
For the lower branch take $s<0$ close enough to zero to maintain the
order, and for the upper branch take $s>0$ similarly. By (3.4),
$\sum_a Y_a J_{ab}=0$ and spatial integration by parts,
$$
 i\partial_z F_\pm(z,w)=G_\pm(z,w).
 \tag{3.5}
$$

Here is an explicit description of the traces as $s\to0^\pm$. Use
frequencies $(\lambda,k)$ dual to $(r,v)$. All exterior gap
frequencies are the same linear forms in both orders,
$$
 A_j=-\sum_{p\le j} k^L_p \quad(1\le j\le\ell),\qquad
 C_j=\sum_{p\ge j} k^R_p \quad(1\le j\le m).
$$
The remaining, middle gap has frequency $A_\ell-\lambda$ in the lower
order and $\lambda+C_1$ in the upper order, using zero for an absent
endpoint. All these gap frequencies for the corresponding order are
nonnegative. At $s=0$ the height exponent in (3.3) is
$$
 h\cdot k=\sum_{j=1}^\ell(h^L_{j+1}-h^L_j)A_j+
           \sum_{j=1}^m(h^R_j-h^R_{j-1})C_j,
 \qquad h^L_{\ell+1}=h^R_0=0 .
 \tag{3.6}
$$
It controls every spectator frequency, with no dependence on $\lambda$.
For nonzero $s$ the exponent is $h\cdot k+s\lambda$. In gap
coordinates the coefficient of the middle gap is $|s|$, and all exterior
coefficients stay uniformly positive near $s=0$, locally uniformly in
the allowed spectator heights.

Thus after testing $r$ against $a\in C_c^\infty(\mathbb R)$, the
traces exist in the distribution sense, depend holomorphically on $w$,
and equal the reduced real kernels tested in $r$ and continued in
spectator times alone by the common multiplier
$$
 e^{ik\cdot v-h\cdot k}\prod_j\rho(A_j)\prod_j\rho(C_j).
 \tag{3.7}
$$
In detail the inverse Fourier test includes
$\int a(r)e^{i\lambda r}\,dr$, rapidly decreasing in $\lambda$.
With gap cutoffs inserted, the exponential gives uniform rapid decay
in $k$, also after differentiation up to polynomial factors. This
proves Schwartz convergence of the frequency tests as $s\to0^\pm$,
by compact convergence and uniform bounds of every higher seminorm.
It applies also to derivatives in $w$, and gives weak continuity up
to the seam as distributions in $r$. At zero the cutoff in the middle
gap can be deleted in each pairing, since the remaining test is Schwartz
and the deleted factor equals one near the corresponding support.
This last deletion is what makes (3.7) identical in the two orders.

By real locality the reduced real kernels defining $G_+$ and $G_-$
agree for $r\in I=(-d,d)$, without any restriction on real spectator
times. Indeed every contributing pair $(x,y)$ is spacelike there.
The field commutation identity for causally separated product tests
implies the distribution identity on this open region by a partition into
product neighborhoods and tensor density, and taking the reference-time
factor out preserves it. Applying (3.7), which operates only on spectators,
therefore gives equal traces of $G_+$ and $G_-$ on $I$ for every
allowed complex $w$. In view of (3.5),
$$
 F_+(r+i0,w)-F_-(r-i0,w)=D(w)\quad\text{in }\mathcal D'(I),
 \tag{3.8}
$$
where the right side is constant in $r$. Indeed its distributional
derivative vanishes. Pairing with any test of integral one in $I$
shows that $D$ is holomorphic in the spectator times.

For each fixed $w$, $F_+-D$ and $F_-$ glue holomorphically through
$I$. To check this directly, regard their weakly continuous horizontal
slices as distributions in $r$ and integrate against tests in $s$
on a small rectangle across $I$. Local equicontinuity follows from
the preceding estimates. The distributional Cauchy–Riemann equation
holds on the rectangle by integration by parts on either side of
$|s|=\epsilon$ and passage to zero. The two boundary terms cancel by
(3.8), and the integrals over the omitted strip tend to zero.
The resulting distribution is holomorphic by the distributional Weyl
lemma (apply the conjugate operator to obtain the Laplace equation).
Consequently both branches separately have finite analytic continuations
near $r=0$, and the difference of their values there is exactly $D(w)$.
This step excludes any unobserved singular term at coincident real times.

### 3.3 Evaluation of the jump and return to real times

Take $w=ih$. Choose a real smooth compactly supported $\eta$ on
$(-1,1)$, equal to one near zero, and put
$\eta_\epsilon(\tau)=\eta(\tau/\epsilon)$.
For $\epsilon$ below the distance to every spectator height, the
Euclidean test $\eta_\epsilon(\tau)\chi(x)$ is a `Window` around
each central point $(0,y)$ under consideration. Applying
`StressLaws.translation`, then smearing the central and spectator spatial
variables as above, gives
$$
 F_{L\,(Y_b B)\,R}(ih)=
 -\int \eta_\epsilon'(\tau) F_{\operatorname{sgn}\tau}(i\tau,ih)\,d\tau
 -\int \eta_\epsilon(\tau) G_{\operatorname{sgn}\tau}(i\tau,ih)\,d\tau .
 \tag{3.9}
$$
Here the right-hand functions are exactly the contour values by
permutation symmetry and the strict Euclidean root identity. For fixed
$\epsilon$ all differentiated window supports avoid collisions, so
ordinary compact integrations and Fubini are justified. The side integral
tends to zero by smoothness on the separated Euclidean side, or by (3.5)
and the analytic continuations just proved. On the lower and upper
half-lines the integrals of $\eta_\epsilon'$ are respectively $+1$
and $-1$. Thus (3.9) tends to the upper value minus the lower value,
giving
$$
 D(ih)=F_{L\,(Y_b B)\,R}(ih).
$$
Both sides are holomorphic for the indicated strict spectator heights
with the central time fixed at zero. Uniqueness on the open imaginary
slice yields the same identity for every $w=v+ih$. When there are no
spectators this is already the desired scalar identity.

To take the remaining boundary, test (3.8) in $r$ by any $a$ supported
in $I$ and in real spectator times $v$ by a Schwartz test. Replace
$h$ by $\delta h$ and let $\delta\downarrow0$. Formula (3.7) converges
after this testing to the original real pairing because the Fourier test in
$k$ now supplies rapid decay, and the common exterior cutoffs are one
near the supports. The same holds for the shorter word on the right,
whose gap frequencies are precisely the exterior ones. Tensor density
in the time and spatial tests and restoration of the reference time
give on $y\in V,\ |t-s|<d$ the distribution identity
$$
 \int\chi(x)\left[
 W_{L\,T_{0b}(t,x)\,B(s,y)\,R}
 -
 W_{L\,B(s,y)\,T_{0b}(t,x)\,R}
 \right]d^3x
  =- W_{L\,(Y_b B)(s,y)\,R}.
 \tag{3.10}
$$
The right side is constant in $t$. The sign is reversed from (3.8)
because the first word in the commutator is the lower branch.

The union of these open regions over $V,d$ contains all pairs in
(3.1), by the strict distance inequality and the plateau condition.
Pair (3.10) with $\varphi(t)g(s,y)$ and arbitrary spectator tests.
The unit integral gives (3.2) by (3.4). Compact spectator tests extend to
Schwartz tests by joint temperedness. The reversed adjoint word identity
(`Fields.general`) and the cyclic span give the assertion for arbitrary
bra and ket vectors in the polynomial domain. Since the outputs lie
in that same dense domain, equality of matrix elements implies equality
of vectors. For a product of compactly smeared fields the usual
commutator Leibniz rule now applies whenever (3.1) holds for each factor.

## 4. Proof of Theorem 1

Suppose $J(f)\Omega$ is supported in $H\ge M>0$. Let $B$ be a polynomial in compactly smeared fields. Its vacuum vector is in $\operatorname{Dom}H$, since the translated test tensors are smooth in Schwartz space and the product vectors are norm-continuous multilinear functions of the tests by the tempered norm-square formula. The charge theorem and the product rule give
$$
 [J(\varphi\otimes\chi),B]\Omega
   =-i\left.\frac{d}{dt}\right|_{t=0}U(t)B\Omega=H B\Omega          \tag{4}
$$
for unit-integral compact time tests and a spatial cutoff satisfying (3.1) for every factor. Centering has no effect on a commutator. The spatial cutoff is required to equal one near every field support.

Take a packet as in Lemma 2 with $e<M/2$. Choose a Schwartz function $a$ of integral one with Fourier support in a small symmetric neighborhood of zero contained in (2). Let $\chi_R(\mathbf x)=\chi_1(\mathbf x/R)$ where $\chi_1$ is compact smooth and one on the unit ball. By Lemma 2
$$
 \langle\psi,[J(a\otimes\chi_R),B]\Omega\rangle=0 .
$$
Cut $a$ off smoothly to $|t|<R/2$ leaving it unchanged on $|t|<R/4$. The change in $a\otimes\chi_R$ tends to zero in Schwartz space by rapid decrease against every power of $R$. The new time integral tends to one, and (3.1) holds for large $R$. Apply (4) with the truncated test divided by its integral. Temperedness gives $\langle\psi,H B\Omega\rangle=0$.

On the packet subspace $H$ is bounded. The vectors $B\Omega$ span a dense subspace by cyclicity, compact approximation of Schwartz tests and joint temperedness. Therefore $H\psi=0$. The joint forward cone below $M/2$ is covered by countably many such packets, so $1_{(0,M/2)}(H)=0$. Take any finite threshold $M\le m_J$ to conclude (1). This proof uses no commutator applied to an energy projection of a field vector.

## 5. A scalar test in the unselected Wilson law

Write $j$ for any fixed degree-four coefficient label representing the **uncentered** time-time component. One can take a real, time-reflection even lift by averaging a representative with its conjugate and its signed reflection. The physical quotient has both symmetries for this component. Write $C(t)$ for its unselected Euclidean two-point value at separation $(t,\mathbf 0)$ for $t>0$. For integers $n\ge1$ set
$$
                D(n)=C(n)-2C(n+1)+C(n+2).
$$
These are ordinary point correlations at nonzero separation. A constant one-point contribution in any phase disappears.

**Corollary 4.** For the designated phase in the [full-support resolution][bary],
$$
     \liminf_{n\to\infty} D(n)^{1/n}\le e^{-M}
             \quad\Longrightarrow\quad m\ge M/2.                 \tag{5}
$$
By [all_characters][every] the same conclusion holds for **every character** of this resolution with the same threshold. In a single such phase using its own $C$, the root limit is exactly $e^{-m_J}$. In particular the conclusion concerns the selected physical Hamiltonian even when the mixed time transfer retains multiple vacuum vectors.

**Proof.** In any of the Euclidean OS spaces, including the mixture, take the point vector $\xi$ of $j$ at time $1/2$ and spatial zero. The [heat semigroup][heat] gives
$$
 D(n)=\int_{[0,1]} x^{n-1}(1-x)^2\,d\mu_\xi(x),
 \qquad x=e^{-H}.
$$
Here the energy symbol refers to that OS space. These numbers are nonnegative and the root limit equals the top of the support of $(1-x)^2\mu_\xi$, with convention zero for the zero measure. This follows by bounding above by the support supremum and below by the mass on each interval approaching it. Thus the measure vanishes on $(e^{-M},1)$. For every nonnegative continuous filter supported there the value in the mixture is the average of the component values, by the [barycenter identity][bary] on separated products and polynomial approximation. The values are continuous in the character by the insertion formula and the uniformly bounded point norms on the compact character space. Full support gives the same vanishing at the designated character.

In the reconstructed theory the centered Wightman two-point distribution is of positive type. Its Fourier measure $\nu$ in the ordering $\langle\Omega,J(0)J(x)\Omega\rangle=\int e^{ip\cdot x}\,d\nu(p)$ is positive tempered on the forward cone. In particular $\|J(f)\Omega\|^2=\int|\int f(x)e^{ip\cdot x}dx|^2\,d\nu(p)$ with the corresponding translated formula. Hence the union of the spectral supports of these vectors has closure $\operatorname{supp}\nu$. By (3.3) the centered Euclidean value at $(t,\mathbf 0)$ is exactly $\int e^{-t p_0}\,d\nu(p)$. The damping makes the Fourier expression continuous in the spatial displacement by the cone. Since $\nu$ has no vacuum atom, uniqueness of moments on $[0,1]$ identifies the positive-energy part of the OS measure with the pushforward of $e^{-p_0}\nu$ by $e^{-p_0}$. This gives the claimed threshold identity and Theorem 1 proves the corollary.

### 5.1 Actual cutoff values, including spatial ties

For the funded Wilson run use [the all-period difference bounds][literal] in their [precise form][bounds] and the [generic point limits][points]. In fact every fixed tuple of distinct continuum positions is admissible in the iterated limit, even with coincident projections on some axes. Take nearby fixed generic points at distance at most $\eta$ from the desired tuple, in a compact neighborhood separated from the collision diagonals. For sufficiently large periods the neighborhood stays physically separated on the torus. For each such period the generic tuple has a small compact neighborhood of cyclically admissible points. Nearest-grid approximants there have the prescribed mesh limit by local uniform convergence and continuity, followed by the prescribed period limit. Move their coordinates one lattice step at a time to the desired approximants. The total physical distance moved is $O(\eta+a_N)$ for fixed arity. The one-step differences of the calibrated kernel are bounded by $C a_N$ on the entire path, with $C$ independent of the period, by the order-one bounds at a common smaller positive separation. Let $\eta\downarrow0$ and use continuity on the separated set. This argument alone gives the assertion in iterated limsup of absolute errors on the extraction mesh.

There are actual inner limits on the **full mesh** for the [funded continuum theorem][funded]. It supplies [PositionsUV][pos] on the full mesh. Use the empty difference list and the [Cluster clause][cluster] at each fixed period on the no-collision patch. The result agrees on generic positions with the extracted finite-period kernel by restricting the mesh. The preceding first-difference argument passes the outer limit through coordinate ties. The prescribed period sequence remains in force.

Apply this argument to the actual two-point kernels with the label $j$ at the three fixed separations in $D(n)$. The coefficient vector is fixed after specifying the hierarchy. Its lattice representatives are the calibrated fields of that extraction. Thus (5) uses one scalar combination of three ordinary Wilson expectations at a time on the original torus, mesh first, then period, then $n$. Equivalently use the spectral measure of a single buffered thermal insertion as in [Wilson histories §2](Wilson-histories.md#2-error-in-the-full-thermal-norm), with its unused ends. One need not bound the count of all states invisible to this insertion. The estimate in (5) is still open.

## 6. The exact energy density in the unselected law

Put $F(t,x)=\langle J_{00}(0)J_{00}(t,x)\rangle$ with both labels uncentered, $x\in\mathbb R^3$, so $C(t)=F(t,0)$. Work directly on the original [hierarchy][hier] of [Final][final]. We use the [OS translations][heat], separated [rotation and stress laws][tensor] and the [derivative rule][diff]. In particular we need no unitary boost on the mixed space.

**Theorem 5.** There are $c\ge0$ and a unique positive locally finite measure $\rho$ of polynomial growth on $[0,\infty)$ such that
$$
 C(t)=c+\int_0^\infty e^{-tE} f(E)\,dE,\qquad
 f(E)=\int_{[0,E^2]} (E^2-s)^{5/2}\,\rho(ds).                    \tag{6}
$$
Write $J_{ab}$ here for the Euclidean stress labels of §3. For $F(t,x)$ insert the spherical average of $e^{i\sqrt{E^2-s}\,\omega\cdot x}$ in the integrand, with probability area on $S^2$. An atom of $\rho$ at zero is allowed. It contributes $E^5\rho\{0\}$ to $f$, separately from the constant $c$.

**Proof.** In the unselected OS space let $\xi_a$ be the point vector at $(a,0)$ for $a>0$. If $\mu_a$ is its joint spectral measure for heat and spatial translations, $d\nu=e^{2aE}d\mu_a$ is independent of $a$, by $\xi_{a+b}=e^{-bH}\xi_a$. It is a positive measure supported in $E\ge0$ and
$$
                   F(t,x)=\int e^{-tE+ip\cdot x}\,d\nu(E,p).
$$
All positive time dampings have finite integral. The [short-distance cap][cap] on $C(1/R)$ bounds $\nu\{E\le R\}$ by a polynomial for $R\ge1$.

Write $G_i$ and $G'_i$ for the correlations with the first or second entry replaced by $J_{i0}$. An infinitesimal rotation $e_0\mapsto e_0+\epsilon e_i$ gives
$$
 (t\partial_i-x_i\partial_t)F+2G_i+2G'_i=0.
$$
Conservation at either end gives $\sum_i\partial_iG_i=\sum_i\partial_iG'_i=-\partial_tF$, since all derivatives at the first point reverse sign together. Taking the spatial divergence leaves the scalar identity
$$
                    t\Delta_x F=(x\cdot\nabla_x+7)\partial_tF .       \tag{7}
$$
Consequently, with $r=|p|$, every compact smooth test satisfies
$$
      \int (r^2\partial_E+Ep\cdot\nabla_p+7E)\phi\,d\nu=0.         \tag{8}
$$
Indeed (7) is this identity on Fourier–Laplace waves, distributionally in space. First smear in space with Schwartz tests. The resulting identity is holomorphic for $\Re t>0$ by exponential damping and rapid momentum decay. Put $t=b+iy$ for fixed $b>0$ and Fourier invert in $y$ to test the distribution against an arbitrary time test times $e^{-bE}$. Remove this factor on compact sets and use tensor density. This argument uses the heat and spatial translation spectra and imposes no cone bound in advance.

On $r>0$ use coordinates $(E,s,\omega)$ with $s=E^2-r^2$ and $\omega=p/r$. The operator in (8) becomes $r^{-5}\partial_E(r^7\phi)$ at fixed $s,\omega$. Thus $r^{-5}d\nu$ in these coordinates has zero $E$ derivative on $E^2>s$. Locally on boxes it is Lebesgue measure in $E$ times a positive transverse measure, since tests of integral zero in $E$ are derivatives of compact tests there. The measures agree on overlapping boxes by testing against a function of integral one. For $s<0$ the entire energy line is connected, and the negative-energy half has no mass, so this part vanishes. On $s\ge0$ the positive branch is $E>\sqrt{s}$. The transverse measure exists on every bounded $s$ interval by taking a common higher energy strip, and these restrictions agree. Spatial rotations give probability area in $\omega$ times a measure $\rho(ds)$. The strip $2R<E<3R$ with $0\le s\le R^2$ bounds $R^6\rho[0,R^2]$ by a constant times $\nu\{E\le3R\}$.

To isolate $r=0$, test (8) against $\phi$ times a smooth cutoff equal to one near $p=0$ and zero outside $r<\epsilon$, obtained by dilation. Its $p\cdot\nabla_p$ derivative is uniformly bounded and supported on a shrinking annulus. Dominated convergence gives $7E\,1_{r=0}\nu=0$. The only remaining term is $c\delta_{(0,0)}$. This proves the representation. Even $C$ alone determines $\rho$. Laplace uniqueness determines $c,f$ by continuity of $f$, and the Laplace transform of $f(\sqrt y)$ in $y$ is $\Gamma(7/2)z^{-7/2}\int e^{-zs}\rho(ds)$ at $z>0$. $\square$

**Consequences.** Write $m_*^2=\inf\operatorname{supp}\rho$, with value $+\infty$ for $\rho=0$. Then $f$ is locally $C^{2,1/2}$ on $(0,\infty)$ by the same regularity of $u_+^{5/2}$. It is zero up to $m_*$ and strictly increasing thereafter. Thus at **any single fixed energy** $M>0$,
$$
 f(M)=0\quad\Longleftrightarrow\quad m_*\ge M
       \quad\Longleftrightarrow\quad \lim_n D(n)^{1/n}\le e^{-M}
       \quad\Longrightarrow\quad m\ge M/2.                         \tag{9}
$$
In the last step use Corollary 4. The threshold of the mixture need not be that of the chosen phase. In fact the same proof of (6) works for each character by [the selection certificate][selection]. The functions $f_i(E)$ are jointly continuous in character and positive energy. Indeed their $C_i(t)$ vary continuously in character by the insertion formula. The strip bound above gives uniform bounds on $\rho_i$ on compact intervals, using $\sup_i C_i(1)<\infty$. Thus the $f_i$ are locally uniformly Hölder bounded with their first two derivatives. Any locally uniform subsequential limit and subsequential limit of $c_i$ give the correct Laplace transform, since the tail at $t$ is bounded by $e^{-tR/2}\sup_i C_i(t/2)$ above $R$. Uniqueness proves the claim. Hence $f(E)=\int f_i(E)\,d\mu(i)$ at every positive energy, and $m_*$ is the infimum of all supported component stress thresholds. Indeed an open character set on which $f_i(E)>0$ has positive measure whenever nonempty. Thus with $m_{\min}=\inf_i m_i$ over the physical gaps of the characters, [all_characters][every] and Theorem 1 give $m_{\min}\le m_*\le2m_{\min}$.

The edge law also records any atom exactly. For $m_*\ge M>0$,
$$
 \lim_{h\downarrow0}\frac{f(M+h)}{h^{5/2}}
                    =(2M)^{5/2}\rho\{M^2\}.
$$
Also $f(E)/E^5$ increases weakly from $\rho\{0\}$. Consequently $t^6(C(t)-c)$ and $(t+1)^8[C(t)-2C(t+1)+C(t+2)]$ decrease weakly to $5!\rho\{0\}$ and $7!\rho\{0\}$, respectively. Substitute $E=y/t$ for the first quantity. For the second use $E=y/(t+1)$ and the decrease of $2(t+1)\sinh(y/(2(t+1)))$ to $y$. Centering the difference at $t+1$ matters for monotonicity. For $m_*\ge M>0$, substitution $E=M+y/t$ instead gives
$$
 \lim_{t\to\infty}t^{7/2}e^{Mt}(C(t)-c)
        =\Gamma(7/2)(2M)^{5/2}\rho\{M^2\}.
$$
Local finiteness gives the edge limits by squeezing between the atom and the mass of the shrinking interval. Polynomial growth gives domination in the integrals.

### 6.1 Extracting the density in any fixed interval of positive times

Fix $b,d,M>0$ and $n\ge1$. Use Chebyshev polynomials $T_j(\cos\theta)=\cos(j\theta)$ and set
$$
 \theta_n(E)=\arccos(2e^{-dE/n}-1),\qquad
 P_n(y)=\frac1n\sum_{j=0}^{n-1}\cos(j\theta_n(M))T_j(2y-1),\qquad
 A_n=\sum_{k=0}^{4n-4}\big([y^k]P_n(y)^4\big)\ C(b+kd/n).
$$
This is a nonnegative quadratic form in the coefficients of $P_n^2$, using only times in $[b,b+4d]$. For $\operatorname{sinc}u=\sin(u)/u$, let $K(u)=\tfrac12\operatorname{sinc}(\sqrt{d/M}\,u)$. Then
$$
 \lim_n\sqrt n\, A_n=e^{-bM} f(M)\int_{\mathbb R} K(u)^4\,du .      \tag{10}
$$
If this vanishes there is a sharper limit
$$
 \lim_n n^{7/4} A_n=e^{-bM}(2M)^{5/2}\rho\{M^2\}
                          \int_0^\infty u^{5/2}K(u)^4\,du.            \tag{11}
$$
Thus even $\liminf_n\sqrt n\, A_n=0$ gives the physical bound in (9).

Indeed $A_n$ integrates $e^{-bE}P_n(e^{-dE/n})^4$ against $c\delta_0+f(E)dE$. The cosine product splits into two geometric sums with angles $\theta_n(E)\pm\theta_n(M)$. Their normalized sizes are bounded by $\min(1,1/(n|\sin(\theta/2)|))$. On $[M/2,2M]$ the derivative of $\theta_n$ is asymptotic uniformly to $\sqrt{d/(nE)}$. Thus the polynomial is bounded by $C/(1+\sqrt n|E-M|)$ there. Outside the interval it is $O(n^{-1/2})$ uniformly by monotonicity and $0\le\theta_n(E)\le\pi$. At $E=M+u/\sqrt n$ the difference sum tends to the sinc integral by Riemann sums and the sum-angle term vanishes. The fourth power permits domination even with weight $|u|^{5/2}$. This proves both formulas by the edge limits above.

For the actual tori, §5.1 gives **uniform** iterated convergence on each compact separated set. Take a finite generic net, use the common one-step bound to compare every tuple with a net point, then send the net radius to zero. Consequently (10) and (11) use genuine Wilson expectations with mesh first and period second for each fixed $n$. The argument gives no rate allowing growing $n$ through these limits. The sums of the absolute coefficients can grow exponentially.

## 7. A sharp fourth moment and a test on two fixed time slices

Fix $0<a<b$ and let $B(x)=F(a,x)-F(b,x)$. Write $r=|x|$ and use $\widehat B(p)=\int e^{-ip\cdot x} B(x)\,d^3x$. Then $B(x)=O((1+r)^{-8})$ and
$$
 B(x)\ge0\quad(r\ge\sqrt3\,b),\qquad
 \widehat B(p)=2\pi^2 |p|^4\int_a^b\int e^{-t\sqrt{s+|p|^2}}\rho(ds)\,dt.      \tag{12}
$$
In particular the constant and quadratic moments vanish, and
$$
 \frac1{24}\int x_1^4 B(x)\,d^3x
   =\lim_{p\to0}\frac{\widehat B(p)}{|p|^4}
   =2\pi^2\int_a^b\int e^{-t\sqrt s}\rho(ds)\,dt.                  \tag{13}
$$
This coefficient is strictly positive for nonzero $\rho$, with contribution $2\pi^2(b-a)\rho\{0\}$ from the null cone. By comparison the Fourier density of $F(a,x)-c$ alone is $2\pi^2 |p|^4\int e^{-a\sqrt{s+|p|^2}}/\sqrt{s+|p|^2}\,\rho(ds)$ away from zero. Dividing that density by $|p|^3$ gives limit $2\pi^2\rho\{0\}$.

**Theorem 6.** For each $M>0$,
$$
 \lim_{R\to\infty}\int_{|x|\le R} \cosh(Mx_1) B(x)\,d^3x
 =
 \begin{cases}
  2\pi^2 M^4\displaystyle\int_a^b\int e^{-t\sqrt{s-M^2}}\rho(ds)\,dt,
                       &m_*\ge M,\\[4pt]
  +\infty,              &m_*<M .
 \end{cases}                                                    \tag{14}
$$
The finite case includes a mass exactly at $M$. Boundedness just along an unbounded subsequence therefore gives $m\ge M/2$. The integral can be replaced by the corresponding Wilson mesh sums with $a_N^3$ weights, taking the two cutoff limits at fixed $R$ before sending $R$ to infinity. This follows by uniform convergence on compact separated sets and the Riemann criterion. No uniform exponential tail bound on the approximating tori is used.

**Proof.** In the spherical representation substitute $|p|=\sqrt{E^2-s}$ with $dE=|p|\,d|p|/E$. Taking the time difference cancels $1/E$ by integration over $[a,b]$, giving (12) in the Fourier sense. In position space this reads
$$
 B=2\pi^2\int_a^b\int \Delta_x^2 K_{t,s}\,\rho(ds)\,dt,\qquad
 K_{t,s}(x)=\frac{t}{\pi^2}\int_0^\infty y\exp[-(t^2+r^2)y-s/(4y)]\,dy .
$$
Here $K_{t,s}$ is the inverse transform of $e^{-t\sqrt{s+|p|^2}}$, by Gaussian integration using
$e^{-t\sqrt{v}}=t(2\sqrt\pi)^{-1}\int_0^\infty h^{-3/2}e^{-t^2/(4h)-vh}\,dh$.
Positive time damping allows the Fourier inversion with all needed momentum powers.

For the sign set $u=t^2+r^2$, $q=r^2/u$ and $g(u)=\int_0^\infty z^3e^{-z-us/(4z)}\,dz$. Twice differentiating the kernel in $u$ gives $t g(u)/(\pi^2 u^4)$. The radial formula $\Delta_x^2=60\partial_u^2+80r^2\partial_u^3+16r^4\partial_u^4$ gives
$$
 \Delta_x^2 K_{t,s}=\frac{60t}{\pi^2u^4}
 \left[
 \left(1-\frac{16}3q(1-q)\right)g
 +\frac43 q\left(1-\frac85q\right)u g'
 +\frac4{15}q^2 u^2g''
 \right].
$$
All three terms in brackets are nonnegative for $q\ge3/4$. For $j=0,1,2$, $u^j|g^{(j)}(u)|\le C e^{-c_1\sqrt{us}}$ with $c_1>0$, by absorbing the polynomial into half the exponential and using $z+us/(4z)\ge\sqrt{us}$. This proves the decay in (12) after integration, and hence (13) by differentiation at zero.

For $s\ge M^2$ one can move the two Laplacians onto the exponential weight under the Gaussian integral. Indeed the absolute integral of $e^{Mx_1}|\Delta_x^2 e^{-yr^2}|$ is at most
$$
 C(M^4+y^2)(\pi/y)^{3/2}e^{M^2/(4y)}
$$
by completing the square. With the remaining factors this is integrable even when $s=M^2$, since the worst power at $y=0$ is $y^{-1/2}$. For $s\ge M^2+1$ the bound after integration decays exponentially in $\sqrt{s-M^2}$ uniformly for $a\le t\le b$. The weighted Gaussian integral therefore gives exactly $M^4 e^{-t\sqrt{s-M^2}}$.

For each fixed $s<M^2$ the coefficient of $g$ in the bracket is at least $1/2$ at sufficiently large $r$. Restrict $z$ to $[1+\sqrt{us}/2,2+\sqrt{us}/2]$ to get $g(u)\ge e^{-2-\sqrt{us}}$. On any narrow cone with $Mx_1/r>\sqrt s+\epsilon$ the weighted integral diverges. The tail is nonnegative for every $s$, so Tonelli proves divergence for any positive $\rho$ mass below $M^2$. The omitted bounded ball has finite integral. $\square$

Thus a signed difference of two ordinary, separated stress correlations tests the exact spectral threshold by a spatial moment. Establishing finiteness for even one $M>0$ on the Wilson trajectory remains open.

### 7.1 Uniform limits at individual lattice momenta

There is also a direct limit of the **full** spatial sums on compact momentum sets $Q$ disjoint from the three coordinate planes. Use $\ell$ for lattice spacing and $P$ for the number of slices. Let $A$ be the single point insertion $j$ in a symmetric buffered time slot of $w$ steps with $\ell w\to a$, rounded with its two buffers equal. With the notation of [Wilson matching §4](Wilson-matching.md#4-local-convergence-on-the-momentum-grid), take $\ell H\to1$ and write
$$
 \sigma_q=\frac{L^3}{Z}\sum_{i:\lambda_i>0,\ j':\ p_{j'}-p_i=q}
       \lambda_i^{P-2w}|A_{ij'}|^2\delta_{(\lambda_{j'}/\lambda_i)^H}.
$$
For every bounded continuous $h$ on $[0,\infty)$, uniformly on the grid in $Q$ in the iterated upper limit of absolute errors,
$$
 \int h\,d\sigma_q\longrightarrow
  2\pi^2 |q|^4\int \frac{e^{-a E_q(s)}}{E_q(s)}
                  h(e^{-E_q(s)})\,\rho(ds),\qquad E_q(s)=\sqrt{s+|q|^2}.      \tag{15}
$$

Here are the details to remove spatial smearing from the cited argument. Apply $k>3$ forward differences with a common physical step tending to $d>0$ along **each** spatial axis to the insertion $A$. By the spectral theorem for finite spatial translations the measure acquires the factor
$\prod_{i=1}^3|e^{id_\ell q_i}-1|^{2k}$ where $d_\ell$ is the rounded step. Choose $d$ small enough that this has a positive lower bound on $Q$. Its moments of every fixed integer order $n\ge0$ are the full Fourier sums for the differenced pair with time separation tending to $a+n$. On compact translates the sums converge by §5.1. Outside a fixed ball the pair correlation is $O_n((1+|x|)^{-k})$ uniformly on centered torus representatives. Indeed retain the $k$ differences on one insertion along a largest coordinate, expand the others, and cut in that direction as in [the proof of Lemma 4](Wilson-matching.md#4-local-convergence-on-the-momentum-grid). Both free gaps have physical width at least $|x|_\infty-O(1)$. After the log-ratio estimate the only required bounds are on two reflected single slots. Their transverse translates cancel and they have strictly positive fixed buffers, so §5.1 gives the same bounds for points. The signed reflection of the calibrated insertion has the corresponding fixed reflected label. Thus the tails are uniformly summable. The limiting moments follow from (6) by spatial Fourier transform, since the differences kill the constant and the remaining density is continuous on $Q$. Divide out the factor. The moment argument of Lemma 4 now gives (15), using one higher moment for tails and determinacy on $[0,1]$. This also proves convergence against continuous tests of polynomial growth.

The inner limits at each sufficiently large **fixed** $L$ also exist. Fix a physical grid point (eventually available for the whole mesh) and any real $0<u<L-2a$. Take $m\ge0$ with $m/H\to u$. The moment of order $m/H$ is an ordinary Fourier sum with time separation tending to $a+u$. Its limit follows from compact fixed-period convergence on the full spatial torus. The same holds at zero. A strictly higher such power gives tightness and uniform integrability at infinity. The varying powers converge uniformly on compact heat intervals when $u>0$. Thus every weak limit has the same real moments throughout this open interval. Their extension to the open vertical strip is holomorphic, by domination at slightly smaller and larger real powers. Restrict to a vertical line there. Fourier uniqueness in $\log\theta$ after positive power weighting identifies the restriction to $\theta>0$, and total mass identifies the possible atom at zero. This proves uniqueness of the weak limit. In particular (15) is a uniform outer limit of actual inner limits for bounded continuous tests.

In particular for $b=a+1$ take $h(\theta)=1-\theta$ to get (12) directly as a limit of full lattice Fourier sums. Formula (13) follows by subsequently letting $q$ approach zero off the planes. These estimates do not divide by a vanishing difference multiplier along a regulator-dependent sequence approaching zero.

At any one such $q_0$, take $h\ge0$ continuous, positive exactly on $(e^{-\sqrt{M^2+|q_0|^2}},1)$ and zero elsewhere. By (15) the filtered weight tends to zero along grid points tending to $q_0$ **if and only if** $m_*\ge M$. In particular this is an exact one-momentum test for the mixed stress threshold, including a null atom, with the consequence for the physical Hamiltonian in (9).

[hier]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Words.lean#L140-L148
[tensor]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Stress.lean#L31-L66
[cap]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Table.lean#L90-L100
[final]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Spec/Closed.lean#L18-L76
[real]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Fields/System.lean#L22-L136
[contour]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Boundary/Contour.lean#L50-L121
[shell]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Stress.lean#L54-L97
[diff]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Differential.lean#L57-L68
[selection]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L136-L148
[star]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Fields/Star.lean#L23-L44
[spectrum]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Spectral/Frequencies.lean#L61-L73
[cover]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Union.lean#L36-L43
[slot]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Differential.lean#L118-L131
[heat]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Dynamics.lean#L56-L71
[bary]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L64-L116
[literal]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L41-L62
[bounds]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L47-L54
[points]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Limits.lean#L52-L68

[every]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L51-L79
[almanac]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Pack.lean#L112-L134
[force]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Implement.lean#L81-L116
[minkT]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Tensor.lean#L19-L42
[reserve]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Charge.lean#L36-L63
[action]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Charge.lean#L80-L94
[probe]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Tensor.lean#L221-L225
[generate]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Implement.lean#L56-L70
[funded]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L50-L66
[pos]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Profiles.lean#L25-L36
[cluster]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Strings.lean#L50-L58
