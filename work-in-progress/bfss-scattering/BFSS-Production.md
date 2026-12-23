# A nonzero physical particle production amplitude at size three

The later [uniform production theorem](BFSS-Production-Norm.md) and [unrestricted Einstein comparison](BFSS-Einstein-Production.md) extend the calculation below to the leading operator on all angular packets.

We compute the first nonzero term of a family of matrix elements of the physical BFSS scattering operator from $1+2$ to $1+1+1$. The outgoing tests have high relative angular momentum in **all three pair frames simultaneously**. Such tests exist and detect a double pole. The calculation uses no factorization ansatz for the physical scattering operator.

## 1. Result

Use full labeled area norms, $k^2/2$ relative energy, and the [Jacobi and spin conventions](BFSS-Three-Color-Source.md#3-three-free-constituents-and-the-source-on-a-labeled-pair). Write $B(k)$ for the production block as in [the matched optical theorem](BFSS-Matched-Breakup.md). Use the internal state of [OpenAI, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf) with tail $\tau$ including its full labeled coefficient. In unit energy variables let
$$
          a=\sqrt{2/3}\,n,\quad n\in S^8,\qquad
          \sum b_i=0,\quad \sum b_i^2=1 .
$$
Here $a$ is the initial singleton transverse momentum, $b_i$ the three final transverse momenta. For $i\ne j$ let $l$ be the remaining label. Define
$$
 t=b_i-a,\quad r=\sqrt2(b_j+a/2),\quad
 p=(2a+b_j)/\sqrt2,\qquad p'=p+\sqrt2\,t .
$$
Let $J_i(r)$ insert the spectator spin in frame $i$ together with the internal vector
$$
     \widehat\tau(r)=-\frac{a_{\rm tail}\Omega}{9(2\pi)^{9/2}}Y(\widehat r),
     \qquad |a_{\rm tail}|^2=1890\sqrt2 ,
$$
using [the traceless Hessian convention](BFSS-Constituent-Exchange.md#3-moving-the-free-equation-to-a-pair-diagonal). Use the [polynomial numerator $P$](BFSS-Transfer-Residue.md#theorem-1-removal-of-extra-transfer-denominators) in the pair $(i,l)$ with the identity on spectator $j$, changing spin frames by the Jacobi rotation. All outputs are expressed in one common frame.

### Theorem 1. A leading production matrix element

Take smooth $f$ on the incoming sphere of degrees at least four. Take a smooth exchange-invariant outgoing test $g$ supported away from all velocity coincidences. At fixed spectator momentum in each of the three frames require zero moments in the pair direction against polynomials of degrees below 40, componentwise. For the kernel formula take the supports also away from $t=0,r=0$ for each summand. Then
$$
 \boxed{\displaystyle
    \langle g,B(k) f\rangle
       = k^{27/2}\langle g,\mathcal B f\rangle+o(k^{27/2}),\qquad
    \mathcal B(b,n)=-\frac{2\pi i}{\sqrt3}
       \left(\frac2{\sqrt3}\right)^9
           \sum_{i\ne j}\frac{P_{il}(p',p)}{2t^2}J_i(r).}
 \tag{1}
$$
There are such tests with **nonzero** coefficient. In particular $\|B(k)\|\ge c k^{27/2}$ for sufficiently small $k$ almost everywhere, and the largest breakup probability is at least $c^2 k^{27}$. The result does not identify the leading operator on unrestricted angles.

## 2. Test from the three-particle side

Let $D_3,D$ be the free triple and binary charges for one fixed label, with shell actions $k d_3,k d$. Write $A=I_6^{(3)}\Gamma_{3,k}^*$ for the separated outgoing wave and $C$ for the matched incoming wave of [Section 4](BFSS-Matched-Breakup.md#4-a-single-physical-test) applied to the binary extension. Set
$$
                 G=QA-k A d_3,\qquad F=QC-k C d .
$$
On the indicated tests and also after applying the respective shell charges divided by $k$, we have with $w=\langle X\rangle$
$$
        \|(1+kw)Gg\|=O_g(k^9),\qquad
        \|(1+kw)Ff\|=O_f(k^{13/2}).
 \tag{2}
$$
The second bound follows by summing (6) of the matched calculation: at $s=kR\le1$ the cost is $k^9 s^{-5/2}$ and $R$ starts at one.

For the first bound let $R$ be the total radius and $W$ the minimum separation, both dyadic with bounded shells included. Put $z=kW$. In a near-pair sector a triple free extension has pointwise size $C_g k^8$, with $k^j$ extra for $j$ derivatives. For the extension of $d_3g$ at least 39 angular moments still vanish in every frame since the multiplier is linear. Thus through four derivatives one gains $\min(1,z^{30})$ by Taylor expansion in the pair variable. For $s>1$ in $W<c_g R$ one may also gain $s^{-M}$ for arbitrary fixed $M$. Indeed the phase is nonstationary on support if the opening is sufficiently small. When $z<1$, apply Taylor's formula with integral remainder first, then integrate by parts on the sphere at each intermediate phase, which stays nonstationary. Outside these sectors the usual sphere bound gains $s^{-17/2}$ at infinity. The separated defect has order four and weight ten in the minimum separation by [the index-six truncation](BFSS-Nested-Wave.md). Multiplying by the volume square root $R^{9/2}W^{9/2}$ gives a shell bound for $Gg$ of
$$
 C_g k^9\,s^{9/2} z^{-11/2}(1+z)^4\min(1,z^{30})\,D(s),
 \tag{3}
$$
where $D=1$ below one, $s^{-M}$ above one in the small sectors and $s^{-17/2}$ above one elsewhere. In particular at comparable distances and large $s$ the exponent is $-11/2$. These estimates include any fixed number of oscillator moments. They give (2).

Use the incoming transform on the triple source, i.e. take the adjoint of the stationary identity for $S^*-1$. With inner product linear on the right this gives
$$
 \langle g,B(k) f\rangle
 =-2\pi i k\big(\langle Gg,C d f\rangle+
                        \langle G d_3 g,C f\rangle\big)
                       +O_{f,g}(k^{31/2}).
 \tag{4}
$$
Here are details of the boundary argument. The reverse-time version of [the charge source identity](BFSS-Breakup-Bound.md#1-a-charge-source-modulo-changes-of-comparison-wave) has sign $+2\pi i$ and uses $T_-$. It applies to $A$ by the same packet proof: the separated lift differs from the scalar identification by decaying coefficients on separated rays, and smooth momentum packets supported away from coincidences have rapid decay outside those rays. On positive compact energy intervals (3) gives the source moment and continuity by truncation. A further charge on the source costs at most $O(\sqrt R)$ in oscillator norms plus one derivative of the extension, still summable with one spatial moment by the same bounds. These estimates justify the packet integrations and moving the charge. For the binary incoming transform insert [the stationary wave formula (9)](BFSS-Threshold-Transform.md#4-fixing-the-two-phases) with the binary lift. The correction to the displayed direct terms pairs $G$ and $F$ via $k^2(H-k^2/2\pm i0)^{-1}$ or $kQ(H-k^2/2\pm i0)^{-1}$. Both forms are bounded by the product of the two norms in (2). For the first use [the spatial boundary estimate (4)](BFSS-Local-Spectral-Density.md#2-reduced-inverses-and-a-spatial-limiting-absorption-bound) and the separate state pole. For the second, on the input side use
$$
           kQ R_{\rm red}=k(P^\perp+(k^2/2)R_{\rm red})Q^{-1}
$$
and the inverse dilation estimate there, with spatial weight on the opposite test. The state pole is killed. Formula (9) with the old lift is equally obtained by its packet proof for the binary source in [the elastic stationary calculation](BFSS-Three-Color-Source.md#1-the-stationary-formula-in-charge-variables). Replacing that wave by $C$ leaves the formula unchanged. For a compact change the direct term cancels its resolvent correction by $(H-k^2/2)R=1$ on the boundary, moving charges first. Truncate the actual change as in Section 4 of the matched proof. The source cutoff error tends to zero in the norm of (2) at fixed $k$ by the vanishing shell norm of the change. Its direct pairing converges by (3). This proves (4).

## 3. The coefficient in position space

Let $\psi=\Gamma_{3,1}^* g$ and
$$
        U=3^{-1/2}\sum_i (\Gamma_{2,1}^* f)(c_i)
                             \widehat\otimes\tau(y_i).
$$
We claim the coefficient in (4) is
$$
                -2\pi i\,\left\langle
                       \sum_{i<l} V_{il}\,\psi,\ U\right\rangle .
 \tag{5}
$$
All integrations here are in free relative positions. For domination, on the separated support in a shell $(R,W)$ the norm of $C f$ is bounded by
$$
       C_f k^{-1} W^{-9/2}
              \begin{cases}s^{9/2},&s\le1,\\s^{1/2}(1+s)^7,&s>1.\end{cases}
 \tag{6}
$$
For the direct separated wave this follows from the tail and the ball estimate, with derivatives of the normalized wave costing at most constants in physical units. For the crossed pieces at $W\ll R$ integrate in the spectator with the near coordinate fixed; its coefficient in the other spectator is $-1/2$, and the other tail costs $R^{-9}W^{9/2}$. For comparable distances use each term's own spectator. The corrections satisfy (6) by (3) of the matched proof, since $R^{-j} W^{j-\theta_j}\le C W^{-9.2}$. On the overlap the internal radius and minimum distance are comparable by [the slice change](BFSS-Nested-Wave.md#2-passage-between-slices). The bound holds also for $df$.

Multiply (3) and (6) by $k$ and divide by $k^{27/2}$. For $s\le1$ this gives at most $C s^9 z^{20}$, for $s>1$ and comparable distances at most $C s^{-5/2}$, and for $s>1$ and $W<c_gR$ an arbitrarily decreasing power of $s$ times $\min(z^{20},z^{-6})$. Thus we can first restrict both scaled radii to compact positive intervals. There the correction in (6) gains $W^{-4.7}$ and disappears. The uncorrected $E$ in $C$ tends after scaling to the singleton ground section times $U$ with the binary extension and tail factors $k^{7/2+9}$. The separated source on the other side has factor $k^{8+10}$ and the volume is $k^{-18}$. Its contraction with the singleton ground is the effective charge correction $B_v=\sum B_{v,il}$ by [the separated formal equations](BFSS-Separated-Forces.md#theorem-1-the-whole-force-before-the-first-nonlinear-charge-equation): the first omitted lift term at index seven contributes only the leading fast charge on a correction, annihilated by ground projection. All these limits hold in oscillator norms on the compact shapes by the uniform Taylor estimates.

Consequently the direct pairings give $\langle B_v\psi,D_3 U\rangle+\langle B_vD_3\psi,U\rangle$, since the free internal tail equation holds off each diagonal. Move $D_3$ onto the left in the first term. The boundary contributions vanish: at a small pair radius the outgoing extension has at least 39 orders of vanishing before the at most five derivatives, dominating both the inverse tenth power and the tail, and at infinity the preceding summable estimates allow a differentiated radial cutoff. More explicitly the charge cutoff on a pair shell costs $1/z$ in scaled variables, still leaving a positive exponent at zero and absorbed at infinity. The square equation $\{D_3,B_v\}=\sum V_{il}$ now proves (5).

## 4. Fourier evaluation

The term where $V$ acts inside the original pair contributes zero. Its spectator momentum is unchanged and would have unit Jacobi length, forcing relative momentum zero, excluded on the test support. To justify this even at the singular axis, cut off the position integral smoothly at large total radius. At the near origin in that pair variable define the product by any finite part after moving derivatives onto the tail. The outgoing vanishing makes this identical on the tests, including all derivatives of point distributions up to the scaling degree excess (at most eleven). In spectator momentum the transform is supported on equality, so convolution with the cutoff approximate identity tends to zero on the separated supports.

In the remaining terms the force and the tail use independent nine-vectors, so the distributions are tensor products in these variables. Moving derivatives by duality and using the Hessian extension for the tail agrees with (5) since the outgoing test kills the contact ambiguities. The same applies to the force extension: at derivative order $j$ its singular coefficient has degree $j-11$, so possible contact terms have order at most two. A large-radius cutoff again convolves by a Schwartz approximate identity. The transformed coefficients and differentiated tails are smooth at the frequencies under consideration by the support exclusions. The convergence there is uniform, by local smoothness and distributional temperedness on the complement of a slightly larger neighborhood. This is the [two-variable cutoff argument](BFSS-Constituent-Exchange.md#3-moving-the-free-equation-to-a-pair-diagonal) with one additional polynomial multiplier.

For the initial term with singleton $i$, the intermediate momenta are $a,b_j,-a-b_j$ in order $i,j,l$ since the force leaves $j$ unchanged. Hence the initial internal momentum is $r$ up to the immaterial pair reversal, and the active relative momenta are $p,p'$. The unchanged spectator delta has Jacobian $(2/\sqrt3)^9$ on integration in $r$, since its Jacobi variable is $-n/2\pm\sqrt3\,r/2$. The force kernel uses Lebesgue measure in its relative variable and is $P_{il}/(2t^2)$ by the transfer theorem. At unit radius the energy restrictions introduce no extra factors. This gives (1).

## 5. Why the angular tests see the double pole

For any skew complex matrix $N$ with $N^2=0$ let $X_i$ be the rotation field in the outgoing pair variable of frame $i$, leaving its spectator fixed. As a linear map of the Jacobi plane tensored with transverse space its generator is $P_i^{\rm pair}\otimes N$ with a rank-one orthogonal projection on the first factor. Thus the three vector fields commute, since the products of their generators vanish. Each has zero divergence and its flow is linear in the parameter. Consequently $X_i^{40}$ kills polynomials of degree below 40 in that pair variable with arbitrary spectator coefficients. The product of all three fortieth powers applied to smooth localized tests (use conjugated fields on the bra test) enforces every required moment by integration by parts and disintegration in the spectator. Symmetrization preserves the conditions. On the incoming sphere use the fourth power of $X_0:a\mapsto Na$ to remove degrees below four in the same fashion.

We show the corresponding differentiated kernel is nonzero away from the excluded loci. Complexify the spheres bilinearly. Consider the summand $(i,j,l)=(1,2,3)$ and write
$$
                T_i=(b_i-a)^2,\qquad R_j=(b_j+a/2)^2 .
$$
There is a transverse double pole at $T_1=R_2=0$ with all other such denominators nonzero. In an orthonormal complex basis take, before multiplying all momenta by $\sqrt{2/3}$,
$$
 a=e_1,\quad z=e_2+i e_3,\quad
 t=e_1-\tfrac32 e_2+\tfrac{i\sqrt{13}}2 e_4,\qquad
 b_1=a+t,\quad b_2=-a/2+z,\quad b_3=-a/2-z-t .
$$
Here $z,t$ are null and $t\cdot(3a/2+z)=0$, giving energy conservation. The active relative momenta have equal nonzero square and null difference. The polynomial numerator on this locus is invertible by [the spin transport residue](BFSS-Transfer-Residue.md#theorem-1-removal-of-extra-transfer-denominators). Although both momenta may be complex, one can rotate the first normalized vector to a real unit vector by a complex rotation and use polynomial covariance. The spin transport is invertible on the complex quadric by the polynomial inverse identity continued from real unit vectors. Meanwhile $R_2\widehat\tau(\sqrt2 z)$ interpreted by polynomial cancellation is a nonzero multiple of $z\otimes z$. Thus the double residue is a nonzero spin map. No other ordered summand has both factors.

Specifically use $N=u v^t-v u^t$ for $u=e_1+i e_5,\ v=e_2+i e_6$. Then
$$
 X_1 T_1=0,\qquad X_1 R_2\ne0,\qquad
        (X_2 T_1)(X_3 T_1)(X_0 T_1)\ne0 .
$$
These follow directly using $X_i b_j=N(b_j-b_l)/2$ for the moving pair. They also verify transversality. Differentiate first by $X_1^{40}$, then the other three powers. In the coefficient of the highest pole $T_1^{-85}$ the term of order $R_2^{-41}$ is the original double residue times nonzero factorials and the displayed nonzero derivatives to their corresponding powers. Indeed all 84 subsequent derivatives must hit the $T_1$ denominator, and all the first 40 must hit $R_2$ to attain that order. No single-pole term can cancel it.

The real product of spheres is Zariski dense in its irreducible complexification, so some real regular point off every excluded locus has nonzero differentiated kernel. Choose smooth bumps on sufficiently small product neighborhoods and constant spin vectors detecting a nonzero entry, then apply the derivatives by duality. Symmetrize in the output. This preserves the pairing since the sum in (1) is equivariant, including the graded reordering, and the three fields are permuted. The resulting tests meet all conditions and the coefficient is nonzero. Normalization and the continuous representative of $B^*B$ give the asserted lower bound. $\square$

[Finite checks](checks/check_bfss_production.py) test the two poles, tangencies, scaling and summability. The restriction on the outgoing tests is essential to this proof. Lower pair harmonics can receive contributions from the physical inner solutions. No equality of the uncompressed five-point amplitude with the Einstein tree is used.

## 6. Comparison on graviton packets

### Theorem 2. The Einstein production coefficient on these tests

Restore the decoupled center spin and choose gravitons on all five legs in constant transverse polarization frames. In the convention $a_{\rm tail}>0$ of the Hessian formula, the coefficient in Theorem 1 on these tests is **minus** the [Einstein tree coefficient (1)](BFSS-Five-Gravitons.md#theorem-1-a-nonzero-production-operator-for-the-einstein-tree), converted to full labeled norms. With the opposite choice of the size-two state the coefficients agree. They are nonzero for some such graviton packets. This is a statement about the projected amplitudes, with a single consistent phase choice, including every surviving diagram.

**Proof.** Use
$$
 \tau_3=\frac{2^{-9/4}}{4(2\pi)^5},\qquad
 \tau_4=\frac{2^{-9/2}}{4(2\pi)^{10}},\qquad
 \tau_5=\frac{(2/9)^{9/4}}{8(2\pi)^{15}},\qquad
 G_0=(2/\sqrt3)^9 .
$$
The full labeled Einstein multiplier is $2\pi i\tau_5/\sqrt6$. For an ordered term in (1), use the two propagator squares $T_i=t^2$ and $2R_j=r^2$. The latter is the square of the incoming size-two momentum minus the outgoing momentum $j$. On their common zero set the tree double residue is the cubic splitting of the size-two leg sewn to the four-point transfer residue. Indeed cutting the $2R_j$ edge first leaves the intermediate plus-one particle, and the remaining four-point energy equality holds there. Both cuts use the [simple tree pole rule](BFSS-Five-Gravitons.md#1-a-residue-with-no-unknown-regular-contribution-to-the-limit). Only graviton polarizations propagate at a cubic end with two external gravitons by [the polarization theorem](BFSS-Einstein-Polarizations.md#theorem-1-equality-with-the-einstein-vertices).

On the matrix side the factors after multiplication by these squares are
$$
    r^2 J_i(r)=-\frac{2\tau_3}{\sqrt2}\,\mathcal V_3,\qquad
    P_{il}/2=-\tau_4\,\operatorname{Res}_{T_i}\mathcal M_4 .
$$
The first uses [cubic normalization (4)–(5)](BFSS-Cubic-Sewing.md#2-normalization-from-the-physical-ground-state), transposed for splitting, with the equal-split full labeled factor $1/\sqrt2$. The second is [the ordered transfer formula (6)](BFSS-Double-Transfers.md#2-coefficients-and-the-sequential-pole). The internal contraction is the spin frame change in (1) since the Jacobi transformations compose, including the center factor. Now $2G_0\tau_3\tau_4=\tau_5$. Thus the sum of the two normalized kernels has zero double residue. The sign here uses the tail itself in the initial wave. A change of its sign multiplies the entire physical production column by $-1$.

To see why these residues suffice, work with harmonic-gauge tree diagrams before taking the angular projection. An internal edge of a five-leg tree cuts off two legs. Two edges cut off disjoint pairs. A pair of final particles gives a denominator depending on the remaining spectator momentum alone and the total momentum. If there is a second edge it either cuts off the two initial legs or uses that same spectator with one initial leg. The initial pair invariant is constant on the unit shell. The only two denominators involving different spectator variables are therefore $T_i,2R_j$ with $i\ne j$. A term polynomial in the final momenta of degree below 40 divided by functions of just one spectator integrates to zero on our tests by the conditional moments. All single-channel terms have this form. Indeed a cubic tree has six momentum factors with components of transverse degree at most two and ten polarization-vector factors of degree at most one in the zero-plus polarization gauge. The harmonic-gauge propagator numerators are constant. This gives the coarse bound 22, also sufficient for contact diagrams.

For the two-variable terms, vanishing of the double residue implies polynomial division modulo the shell, as follows. Allow arbitrary overall transverse scale and put $z=b_j+a/2$. The two null equations and shell together generate the homogeneous ideal
$$
              (t^2,z^2,t\cdot(3a/2+z)).
$$
This follows by substituting $b_l=-a/2-z-t$ in energy conservation. The ideal is prime: for $t\ne0$ the last equation is one affine hyperplane in $a$ over the product of the two irreducible null cones. At $t=0$ the dimension is at most seventeen versus the expected twenty-four. Thus it is a complete intersection with just one component, generically smooth and hence reduced. The residue comparison holds on its dense generic locus by the same transfer and cubic identities at any scale, equivalently by transverse scaling of the tensors. Each combined numerator over the two propagators is therefore a polynomial combination of the generators. On the energy shell only single denominators remain, with no increase in numerator degree by homogeneity of the ideal. This proves the comparison.

Finally the double residue is nonzero already on gravitons. Keep $a,z$ of Section 5 and replace $t$ there by $\lambda t$ for small nonzero $\lambda$. The cubic splitting with a nonzero null relative vector couples gravitons: take opposite circular modes in a plane perpendicular to $a,z$ on the parent and outgoing $j$, and on the intermediate leg take a transverse null polarization with nonzero pairing with $z$, orthogonal to that plane. The [cubic formula](BFSS-Einstein-Polarizations.md#theorem-1-equality-with-the-einstein-vertices) gives a nonzero square. The other transfer numerator tends to a nonzero scalar times the identity on the active spin pair, since the two normalized relative momenta coincide at $\lambda=0$ with nonzero square. Hence some external graviton contraction stays nonzero for small $\lambda$. The other denominators and the transversality tests in Section 5 remain nonzero for generic such $\lambda$ by polynomial dependence. The same differentiated-kernel argument then gives nonzero physical graviton matrix elements. $\square$
