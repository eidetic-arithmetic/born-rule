# The three-particle production amplitude in operator norm

Use the relative undeformed size-three model at energy $k^2/2$, with the full labeled angular norms and exchange convention of [the distribution theorem](BFSS-Full-Production.md). Write $B(k)$ for the $1+2\to 1+1+1$ scattering block and $\mathcal P$ for the coefficient in equations (2)–(5), (9) there. The zero states and charge square are those of [OpenAI, Theorem 1.1 and Proposition 2.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf).

### Theorem 1. Uniform production and loss of elastic probability

For some $\nu>0$,
$$
 \boxed{\displaystyle
  \|k^{-27/2} B(k)-\mathcal P\|_{\mathrm{op}}\le C k^\nu .}
 \tag{1}
$$
Consequently, with $S_{12}$ the elastic block,
$$
 \left\|k^{-27}(1-S_{12}^*S_{12})-\mathcal P^*\mathcal P\right\|_{\mathrm{op}}
        \le C k^\nu .
 \tag{2}
$$
These statements use the usual almost-everywhere energy convention, with (2) also valid for the continuous elastic representative. The maximal breakup probability is $k^{27}(\|\mathcal P\|^2+O(k^\nu))$ with strictly positive leading constant by [nonvanishing and the kernel theorem](BFSS-Production-Kernel.md). In (1) both packets may vary with energy, including concentration at coincident velocities. No pointwise convergence of the scattering kernel is asserted.

The key issue is the internal radius of a pair. In a binary tube with external radius of order $1/k$, the available source has norm of order $k^9$ at bounded internal radius. The ordinary comparison of spectral transforms has an unspecified positive power gain. We first move the source, in its pairing with the exact outgoing transform, until the total norm at that external scale costs at most $C_\epsilon k^{27/2-\epsilon}$. The pair state has to be treated separately at every step.

## 1. The source and its derivatives

Use a fixed real unit charge label. Let $T_3$ be the triple output of $T_+(k)$, and let $d,d_3$ be the binary and triple shell charges divided by $k$. Denote by $\Pi_\pm$ the two spectral projections of $d_3$. For either sign write
$$
 U=\Pi_\pm k T_3,\qquad \lambda=\pm k/\sqrt2.
$$
Then $UQ=\lambda U$ on compact graph tests. We use the [triple trace bound, Theorem 1](BFSS-Triple-Trace.md) with $a=8$ and $a=1$. For any source $v$ on a physical shell $\langle X\rangle\asymp R$, $s=kR$, this gives
$$
   \|Uv\|\le C m(s)\|v\|,\qquad m(s)=\min(s^8,s).
 \tag{3}
$$
The [threshold transform comparison (1)](BFSS-Threshold-Transform.md#theorem-1-norm-comparison-on-all-open-channels) gives, for some $\gamma>0$,
$$
 \|(U-\Pi_\pm \Gamma_{3,1}\mathsf U_{1/k}^* J_3^*)v\|
       \le C k^\gamma(1+s)\|v\| .
 \tag{4}
$$
Here $J_3$ is the scalar singleton identification. We use (4) only on a range of scaled radii growing as a small inverse power of $k$.

For ordinary incoming harmonic degrees at least four, the [matched wave](BFSS-Matched-Breakup.md#4-a-single-physical-test) $C$ has charge source $F=QC-kCd$. By [the charge identity](BFSS-Breakup-Bound.md#1-a-charge-source-modulo-changes-of-comparison-wave),
$$
          B(k) f=-2\pi i(d_3 kT_3 F f+kT_3 F d f).
 \tag{5}
$$
Use unit input norm throughout. Both $f$ and $df$ have degrees at least three. We estimate each term for both $U$ separately. The outside multipliers have degree at most one, and $\Pi_\pm$ is also affine in momentum.

Use dyadic shells including the bounded ball. On a binary shell write $c$ for the spectator position, $R_0\asymp |c|$, $Y$ for the internal tuple and $W\asymp\langle Y\rangle$. Use the unitary fiber coordinates with normal variable $\sqrt{|c|}\,z$. Set
$$
 t=kR_0,\qquad M=(k+R_0^{-1})^{-1},\qquad
 A_t=k^9 a(t),\qquad a(t)=\max(t^{-5/2},t^{-3/2}).
$$
We take $k$ small, so $M\gtrsim 1$ and $M\asymp k^{-1}\min(t,1)$. For any sufficiently small $\epsilon>0$ the source on the tube has shell norm at most
$$
                       C_\epsilon A_t W^{-9/2+\epsilon}.
 \tag{6}
$$
On the comparable region use $W\asymp R_0$ and the physical radius for $R_0$. A fixed bounded ball costs $O(k^{13/2})$.

Here are the differentiated bounds needed below. In (6) on a smaller tube one may include a fixed finite number of normal oscillator words, internal words in $\partial_Y,[Y,Y]$ at cost $\sqrt W$ per letter, and $\partial_c$ at cost $M^{-1}$ per derivative, in smooth local frames. The estimate without extra derivatives is [the full source bound in Section 2](BFSS-Full-Production.md#2-lower-powers-cancel-before-coefficient-extraction), from [deep overlap](BFSS-Deep-Overlap.md), with its loss reduced to $\epsilon$. Indeed $k^{-1}R_0^{-10}$ times $t^{15/2}$ or $t^{17/2}$ gives $A_t$. To verify the derivative version, differentiate the canceled remainder in [the proof of (6) for the matched wave](BFSS-Matched-Breakup.md#4-a-single-physical-test). Its internal coefficients have the stated word bounds, also for the slow solves by their inhomogeneous equations. For the shifted wave terms the [slice estimates and Taylor remainders](BFSS-Nested-Wave.md#2-passage-between-slices) give the same bounds. In the scaled near and far coordinates each extra center derivative of coefficients costs $R_0^{-1}$. The spectator arguments are linear in $c$ up to the shifts there or the crossed near vector. Their first center derivatives are bounded and higher ones gain $R_0^{-1}$ per additional derivative, allowing oscillator polynomials. The intermediate shifts have bounded inverse Jacobians in $c$. Thus differentiating the free wave uses the same ball estimate with an additional factor at most $k+R_0^{-1}$ per derivative. In detail, below one the first three ordinary Taylor degrees vanish, so adding derivatives to $R_0^l\partial^l$ with the corresponding powers of $R_0$ preserves the bound $Ck^{-1}t^{15/2}$. Above one each additional derivative with its radius costs at most $Ct$. Internal differentiation of the shifts in units of $\sqrt W$ is bounded by the same slice formulas, and physical derivatives of the free extension on the ball cost at most fixed constants in (6). These arguments apply after smooth shell localization in $c$.

We record a useful strengthening for input supported in ordinary harmonics above $L=\lfloor k^{-b}\rfloor$, $b>0$. If $t\le k^{-\delta}$, $0<\delta<b$, all these bounds gain $C_N k^N$ for every fixed $N$. Indeed the phases of the incident extension on the enlarged balls have arguments bounded by $Ct$, also on the shift segments. Expand the exponential through degree $L-O(1)$, allowing for the fixed derivatives and the multiplier $d$. The retained terms pair to zero. The factorial remainder is smaller than any power of $k$, even after any fixed polynomial losses since $t\gtrsim k$. This also covers comparable distances and the bounded ball.

## 2. Eliminating small internal radii

Let $I$ be the [physical binary lift through weight five](BFSS-Three-Color-Lift.md#7-the-physical-cutoff-and-its-source), for the same charge used in $U$. Write $D$ for the free spectator charge, $Z=QI-ID$. The section $L_0$ below is the exact fast kernel section for this charge at the actual $c,Y$ (called $L$ in that lift). It need not be the section used in producing $F$.

We show that for each initial shell $t$ its contribution to $UF$ on the indicated input can be written as a bounded finite sum of
$$
 \begin{array}{ll}
 Uv_t,&
    \|v_t\|\le C_\epsilon A_t M^{-9/2+\epsilon},
         \quad \langle X\rangle\asymp R_0\text{ on its support},\\
 UI h_t,&
    \|\partial_c^j h_t\|\le C_\epsilon A_t M^{-j},
         \quad |c|\asymp R_0\text{ on its support},\quad 0\le j\le 3 .
 \end{array}
 \tag{7}
$$
The same extra gain for high input on small $t$ holds throughout. Comparable distances and $W\gtrsim M$ in (6) already give the first line by summation. Include bounded $R_0$ there too. We assume $R_0$ sufficiently large below.

For the remaining terms work on $W\lesssim M$ inside a small fixed aperture. Keep the differentiated shell bounds of (6) with envelope
$$
                 B_\theta(W)=A_t W^{-9/2+\epsilon}(W/M)^\theta
 \tag{8}
$$
for successive nonnegative half-integers $\theta$, initially zero. At $\theta\ge9/2$ summing (8) gives the first line of (7). We work with smooth internal cutoffs, starting at a sufficiently small multiple of $M$. At each step a slightly larger multiple can be used, still inside the binary plateau. There will be at most nine increases along any branch. Terms already at $W\asymp M$ can always be sent to the first line. Use the full normal fibers for projection and the inverse, then restore a smooth cutoff in $|z|/|c|$. Its omitted tails and derivative errors on that transition gain any fixed power of $R_0^{-1}$ by the oscillator words, so also give the first line. Equivalently extend the slice coefficients with the cutoffs of [the uniform oscillator bounds](BFSS-Unequal-Separations.md#5-bounds-for-the-remaining-coefficients) and restrict the calculation to the physical chart at the end. We keep sufficiently many derivatives and words at the start for the finite number of steps.

**Fast complement.** Split the current source by the orthogonal section projection $L_0 L_0^*$ and its complement. For the complement $v^\perp$ use the exact reduced inverse of the fast charge $E$. By [the fast inverse (7)](BFSS-Unequal-Separations.md#4-the-fast-line-uniformly-over-all-shapes), $w=E_\perp^{-1}v^\perp$ has bounds $C R_0^{-1/2}B_\theta$ with the same derivative costs. The maps respect the residual equivariance on the slice. Since $U(Q-\lambda)w=0$ after cutting, replace $v^\perp$ under $U$ by $-(Q-E-\lambda)w$, up to the normal tails just described. The remaining charge costs at most $C\sqrt W$ by the internal word bounds, the horizontal derivative estimate and [the coefficient table (8)](BFSS-Unequal-Separations.md#5-bounds-for-the-remaining-coefficients). Thus we gain $(W/R_0)^{1/2}\le(W/M)^{1/2}$. These estimates allow fixed further derivatives by the same coefficient bounds.

**Internal complement.** Write the section component as $L_0 f_0(c,Y)$ and let $\Phi$ be the normalized pair state, with spectator identity understood. Set $h(c)=\Phi^* f_0(c,\cdot)$, so
$$
             \|\partial_c^j h\|\le C A_t M^{-\theta-j}
$$
by (8) and the state shell norm $O(W^{-9/2})$. Solve on the entire internal space
$$
       q u=f_0-\Phi h,\qquad \Phi^*u=0,\qquad
       \|u\|_{W}\le C W B_\theta(W).
 \tag{9}
$$
Here $q$ includes the spectator grading, and the norm includes $c$. To obtain (9) split $f_0$ over shells $W'$ and subtract the state projection separately. Use [weighted inversion](BFSS-Weighted-Charge.md#theorem-1-exact-exterior-bound-fredholm-criterion-and-index) at the two weights
$$
          \alpha\pm\eta,\qquad
          \alpha=7/2-\epsilon-\theta,\qquad 0<\eta<\epsilon/2 .
$$
For $\theta=0,1/2,\ldots,4$ both lie in $(-9/2,7/2)$. The state projection is bounded in the domain and target weights by the state moments, and the two perpendicular inverses agree by nesting and uniqueness. This also proves the bound at the negative weights by the bounded inverse theorem on the complement. Taking the better estimate gives $CW B_\theta(W)\min(W/W',W'/W)^\eta$ for each piece, summable. Center derivatives commute with the internal inverse. The [local word estimate](BFSS-Three-Color-Lift.md#2-a-weighted-inverse-on-the-internal-continuum) applied to (9) gives the internal word bounds with the same costs, since the right side has envelope $C B_\theta$.

Choose a cutoff $\chi$ in $\langle Y\rangle/M$ equal to one on the support of $f_0$. Subtract $(Q-\lambda)L_0\chi u$ under $U$. The remaining state term is $\chi L_0\Phi h$. All other terms have envelope $C B_{\theta+1}$. Indeed $E L_0=0$ and the internal charge on $u$ was used in (9). The slow Clifford symbols pass through the even section. The center derivative, $\lambda$, and the derivative of $\chi$ cost $O(M^{-1})$. Derivatives of the section and the horizontal frame cost $O(R_0^{-1})$ in fixed oscillator norms. The remaining zeroth order coefficients cost $O(R_0^{-1})$ and the derivative coefficients $O(R_0^{-3/2})$, so even an internal derivative costing $\sqrt W$ is allowed. Multiplication by $W$ from (9) gives the claimed gain. All subtractions here use compactly cut graph tests. Local regularity and compact graph approximation justify the identities for the indicated norms.

**State.** Retain $Ih$ for the second line of (7) and return the difference $\chi L_0\Phi h-Ih$ to the procedure. On the common plateau only the positive weights $i$ of $I$ enter. By [the sharpened indices](BFSS-Breakup-Bound.md#theorem-3-a-rate-independent-of-the-threshold-transform-power) at derivative order $l$ each costs at most
$$
         C A_t M^{-\theta} R_0^{l-i} M^{-l} W^{i-6},
             \qquad 3/2\le i\le6,\quad l\le i,\quad l\le2 .
 \tag{10}
$$
For $W\le M$ this is bounded by $C B_{\theta+3/2}$, using $M\le R_0$ and $W\ge1$. For $W\gtrsim M$ the leading state alone costs at most $C A_t M^{-9/2}$ after summation. In (10) the sum for $i<6$ is bounded by $C A_t M^{-\theta-6}(M/R_0)^{i-l}$, and at six the extra $1+\log(R_0/M)$ is absorbed by $(M/R_0)^{6-l}$. This includes the difference of the cutoffs. The same bounds hold with the differentiated costs on the part returned to the procedure. This finishes the finite iteration proving (7).

## 3. Propagating the state source

The second line of (7) still has a large norm before applying $U$. Use the outgoing free binary solution
$$
 b_t=(D+\lambda)(D^2-k^2/2-i0)^{-1}h_t .
$$
The [radiation identity (3)](BFSS-Triple-Trace.md) gives the exact formula
$$
                 UI h_t=-U Z b_t .
 \tag{11}
$$
Indeed $(D-\lambda)b_t=h_t$, and $U(Q-\lambda)I b_t=0$. For smooth compact center sources use this identity directly. Approximation on a slightly enlarged annulus is also permitted by the following bounds.

On a new dyadic shell $|c|\asymp R$, including the bounded ball, put $s=kR$. Then
$$
 k\|\partial_c^j b_t\|_R
       \le C A_t (k+R^{-1})^j K(s,t),\quad 0\le j\le3 ,
 \qquad
 K(s,t)=
 \begin{cases}
 (st)^{9/2}/\max(s,t)^8,&s,t\le1,\\
 s^{1/2}t^{9/2},& s>1\ge t,\\
 t^{1/2}s^{9/2},& t>1\ge s,\\
 st,&s,t>1 .
 \end{cases}
 \tag{12}
$$
Scale by $k$ unitarily in the nine spectator variables. For $j=0$ the kernel of the resulting unit-frequency charge inverse is $O(|x|^{-8})$ below one and $O(|x|^{-4})$ above one by the outgoing Helmholtz kernel and one derivative. Explicitly the scalar kernel is a constant times $|x|^{-7/2}H_{7/2}^{(1)}(|x|)$, whose half-integral Hankel function is an exponential times $|x|^{-1/2}$ times a polynomial of degree three in $|x|^{-1}$. For separated shells multiply the kernel bound by the square roots of the two volumes. At comparable small radii Young's inequality costs $C s$ by integration over a ball of radius $C s$. This also covers overlapping radii of order one. For both radii large use the free two-sided spatial resolvent estimate for the charge, at unit scale. For instance write the scalar resolvent term in the bilinear form with a factor $|c|$ on each test as in [the free estimate following (4)](BFSS-Local-Spectral-Density.md#2-reduced-inverses-and-a-spatial-limiting-absorption-bound). For the charge numerator transfer $D$ to the source, whose scaled derivative on $t\ge1$ is bounded by (7). This gives $Cst$.

For higher derivatives use the interior first-order elliptic estimate for $(D-\lambda)b_t=h_t$ on enlarged shells. It follows by applying the free gradient bound $\|\nabla v\|=\sqrt2\|Dv\|$ to nested cutoffs and derivatives. Each differentiation costs at most $C(k+R^{-1})$ on $b_t$, with additional terms $(k+R^{-1})^{j-1-l}\|\partial^l h_t\|$ for $0\le l<j$. Where the source occurs $s\asymp t$ and $K(s,t)\gtrsim k/(k+R^{-1})$, giving (12).

At derivative order $j\le3$ the [old physical defect](BFSS-Three-Color-Lift.md#7-the-physical-cutoff-and-its-source) has coefficient norm $O(R^{j-11/2})$, including the cutoff edge. Its support at radius $R$ has comparable physical radius. Combining (12) with (3), the contribution from $(s,t)$ to $k^{-27/2}UZ b_t$ is bounded by a constant times
$$
            a(t)K(s,t) s^{-11/2}(1+s)^3 m(s).
 \tag{13}
$$
This follows from $k^{-1} k^9 k^{11/2}=k^{27/2}$. For $t\le s\le1$ the bound is $Cs^{-1}t^2$, and for $s\le t\le1$ it is $Cs^7t^{-6}$. For $s\ge1\ge t$ it is $Cs^{-1}t^2$, for $t\ge1\ge s$ it is $Cs^7t^{-1}$, and for both large it is $Cs^{-1/2}t^{-1/2}$. In particular both dyadic sums converge, even with the extra factor
$$
            \max(s,s^{-1},t,t^{-1})^{1/4}.
 \tag{14}
$$
For the first line of (7), normalization by $k^{27/2}$ and (3) instead give
$$
       C_\epsilon k^{-\epsilon} a(t)
                   \min(1,t)^{-9/2+\epsilon}m(t)
          \le C_\epsilon k^{-\epsilon}\min(t,t^{-1/2}).
 \tag{15}
$$
This has the same summability in $t$ after removing $k^{-\epsilon}$. In particular there is no need for a large-radius bound on a differentiated angular test in (11).

## 4. A power error on smooth packets

For the incoming projection $P=P_{\ge4}$ and some $\rho>0$, $m_0<\infty$, we will use
$$
 \big|\langle g,(k^{-27/2} B(k)-\mathcal P)P f\rangle\big|
      \le C k^\rho\|g\|_{C^{m_0}}\|f\|_{C^{m_0}} .
 \tag{16}
$$
Here and in this section the angular seminorms are on the two unit spheres. We detail why the convergence argument of [the distribution theorem](BFSS-Full-Production.md) gives a power. All the following bounds use only fixed orders of smooth seminorms.

* The reverse resolvent error in [outgoing reduction (7)](BFSS-Outgoing-Pair.md#corollary-2-reduction-to-direct-pairings) costs $O(k^{1/2})$ after normalization.
* Use [estimate (8) and the subtraction in Section 4](BFSS-Full-Production.md#3-convergence-of-the-coefficient-formula) for the integrated near and correction terms. Write $L_W,K_W,H_\infty$ as there. After removing the lower powers, which cancel by that proof, and the coefficient at ten, the remainders from $L_W,K_W$ cost at most
$$
 C\int_{W_0}^{1/k} W^{-1}(kW)^{1/2}\frac{dW}{W}
 + C\int_{1/k}^\infty W^{-1}\frac{dW}{W}
       = O(k^{1/2})
$$
for a fixed positive lower cutoff $W_0$. The homogeneous term has no order-ten logarithm. Its omitted scaled interval $0<\rho'<k$ after the lower subtractions costs $C\int_0^k(\rho')^{1/2}d\rho'/\rho'$. This uses the half-step Taylor error there.
* At comparable separations the normalized dyadic bounds of that proof are $C s^2$ below one and $C s^{-11/2}$ above one, with $s$ the scaled total radius. For the state term $k[J,F]$, multiply the two estimates in [Section 2 there](BFSS-Full-Production.md#2-lower-powers-cancel-before-coefficient-extraction). The normalized bound is $Cs^2 W^{-8}$ below one and $C s^{-7/2} W^{-8}$ above one, taking the small losses in the source and outgoing construction sufficiently small. The same bounds hold for the corresponding limits. Thus restricting to $k^u\le s\le k^{-u}$, and in the state term $W\le k^{-u}$, costs $O(k^{2u})$ for $0<u<1/4$.
* On these truncated regions ordinary Taylor estimates have at most polynomial losses in $s,s^{-1},W$. More explicitly, on a scaled comparable shell the expansion in inverse physical distance of the separated lift and defect has its first omitted power at least $R^{-1/2}$ relative to the retained weight, with $R=s/k$. The smooth scaled shape bounds of [the separated calculation](BFSS-Nested-Wave.md#1-regularity-of-the-divided-coefficients) apply on this compact set of ratios. On a state shell $W/R\lesssim k^{1-2u}$, so the binary cutoffs in this ratio are on their plateau. Expand the source one half step beyond the coefficient $F_{10}$ and the outgoing correction through its constant term. This uses the smooth expansion in $\sqrt{W/R}$, the shift formula and oscillator estimates of [the nested calculation](BFSS-Nested-Wave.md), and the finite moving factors in the inner correction. In the defect the powers below ten cancel identically. The next Taylor error relative to the extracted power of $k$ gains at least $k^{1/2}$. To see the uniformity, each ratio derivative has at most polynomial oscillator losses in the scaled coordinates of the slice change. Each unscaled coefficient on $W$ has a fixed power bound by the shell classes, and a Taylor shift derivative on a free extension costs its argument derivative times a bounded momentum moment. At fixed scaled spectator these argument derivatives use only powers of $s,W$ and their ratio, with smooth shape factors. Internal solutions are kept fixed during the expansion. In the outgoing correction the bounded pair-direction multiplier is integrated against the packet and requires no differentiation. Normal cutoff tails gain arbitrary inverse powers of $R$ by moments. Thus, including scaled volumes, both errors per shell are bounded by $C k^{1/2}(1+s+s^{-1}+W)^N$ for some fixed $N$, omitting $W$ at comparable distances.

Choose $u$ small enough that $uN<1/4$ and absorb the at most logarithmically many shells in each variable by decreasing the exponent. This proves (16) for some fixed $\rho>0$. No rate for a limiting absorption estimate beyond those already used in the distribution theorem is needed here.

## 5. Removing both angular cutoffs in norm

Write $X(k)=k^{-27/2}B(k)P$. Let $P_L^{(2)},P_L^{(3)}$ project onto ordinary harmonics of degrees at most $L$ in the two energy spheres, retaining the spin and exchange conventions. For **any** fixed $b>0$ and $L=\lfloor k^{-b}\rfloor$ we claim that, for some $\eta_b>0$,
$$
 \|X(k)(1-P_L^{(2)})\|+
 \|(1-P_L^{(3)})X(k)\| \le C_b k^{\eta_b}.
 \tag{17}
$$
The proof also works when $L$ is any fixed comparable multiple of $k^{-b}$.

First restrict $s,t$ in (13), or $t$ in (15), to $[k^\delta,k^{-\delta}]$. By (14)–(15) the operator norm cost is at most $C_\epsilon k^{\delta/4-\epsilon}$. Here we sum bounds on the actual outputs under $U$. Choose
$$
       0<\delta<\min(b,\gamma/20),\qquad
       0<\epsilon<\min(\delta/8,1/20).
$$
On the remaining shells the high input assertion follows from the $k^N$ improvement of (6) proved in Section 1, inherited linearly by (7) and (12).

For high output first replace $U$ on each retained source by the free expression in (4). Relative to the majorants (13) and (15) the cost of this replacement is bounded by the factor
$$
           C k^\gamma(1+s)/m(s) \le C k^{\gamma-8\delta}
$$
using $t$ in place of $s$ in (15). Thus even the loss $k^{-\epsilon}$ is allowed. For the free transform, $\mathsf U_{1/k}^*J_3^*$ maps the shell source boundedly in norm to a function supported in a ball of scaled radius $Cs$ by the tube coordinates. On that ball the high output projection of the Fourier restriction, including the sign projection and any outside multiplier in (5), costs $C_N k^N$ for every fixed $N$. Indeed the restriction kernel is a constant times the plane wave. Truncate its Taylor series in the angular variable at degree $L-2$, leaving room for the two affine multipliers. The high projection kills the polynomial. The remainder is bounded uniformly by $C e^{Cs}(Cs)^{L-1}/(L-1)!$ on the ball. Even after multiplying by the square root of its volume and dividing by $m(s)$, this gains any power since $s\le k^{-\delta}$ and $\delta<b$. This proves (17). All approximations here are on the exact sources after the charge identities. There is no uniform smoothness hypothesis on either angular packet.

## 6. Identifying the operator limit

The smooth norm on harmonics through $L$ is bounded by $C(1+L)^p$ times the angular norm for some finite $p$ by spherical Sobolev estimates on the two spheres. Thus (16) bounds
$$
 \|P_L^{(3)} (X(k)-\mathcal P P)P_L^{(2)}\|
                      \le C k^\rho (1+L)^{2p}.
$$
Choose $b>0$ so small that $2pb<\rho$. Comparing $k$ and $k/2$ with the **same** $L$ and applying (17) to both gives
$$
                 \|X(k)-X(k/2)\|\le C k^\nu
$$
for some $\nu>0$. Work on a common full-measure set with all dyadic descendants, using separability for the packet estimates. Telescoping gives convergence in norm along these descendants with error $O(k^\nu)$ from the starting value. The limit is $\mathcal P P$ by (16) on dense smooth tests. This proves the power error without requiring a quantitative harmonic tail estimate for the limiting kernel.

Finally use [the finite Clifford recovery (9)](BFSS-Full-Production.md#5-all-incident-polarizations-and-harmonics). The same finite sum of compositions with bounded operators takes $B(k)P$ to $B(k)$ and $\mathcal P P$ to $\mathcal P$, by exact charge intertwining and the bounded inverse of the averaged projection. This gives (1). The two open partitions and unitarity give $1-S_{12}^*S_{12}=B^*B$ almost everywhere. Equation (2) follows by multiplication and extends by continuity on the elastic side. $\square$

[Finite checks](checks/check_bfss_production_norm.py) cover the inverse weights, dyadic cones and normalization.
