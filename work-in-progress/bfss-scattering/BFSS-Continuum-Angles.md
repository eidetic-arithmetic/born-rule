# The continuum four-point coefficient of matrix scattering

At fixed total matrix size the longitudinal momentum fractions are discrete. Yet the complete two-particle coefficient in the low-energy limit has a continuum limit as an operator, including at grazing incidence and small longitudinal momentum. Its inverse, up to a constant, is an order-seven function of the spherical Laplacian in **nine** angular dimensions. Thus one additional rotation direction appears in a scattering calculation starting with eight angular dimensions and an integer.

## 1. Result and order of limits

Use the [all-size massless collision theorem](BFSS-All-Size-Amplitude.md#theorem-1-all-binary-splitting-coefficients-and-all-massless-pair-amplitudes), with total plus momentum $N$, relative energy $k^2/2$, and
$$
s=Nk^2,\qquad \kappa^2=16\pi^5,\qquad
A_N=\lim_{s\downarrow0}\frac{S_N^{(2)}(\sqrt{s/N})-1}{i s^{9/2}}
       =N^{-9/2}\mathcal K_N .
\tag{1}
$$
Remove the spin rotation by multiplying the input and output coordinates by $L(e)^*$. Then $A_N$ is scalar on spin and acts on $f_{\bar m}(-e)=f_m(e)$ with norm squared $\tfrac12\sum_{m=1}^{N-1}\int_{S^8}|f_m|^2d\Omega_8$. Write $z_m=m/N$, $h=1/N$, and set
$$
r(z)=\sqrt{z(1-z)},\qquad
a(z,e)=(2z-1,2r(z)e)\in S^9,\qquad
w(z)=256\,r(z)^7.
$$
The area element is $d\Omega_9=w(z)\,dz\,d\Omega_8$. On the cells $|z-z_m|<h/2$ define
$$
(J_N f)(a(z,e))=\sqrt{\frac{N}{2w(z)}} f_m(e).
\tag{2}
$$
Put zero elsewhere. This is an isometry into $\mathcal H=L^2_{\rm even}(S^9,d\Omega_9)$, with a fixed spin tensor factor understood. Endpoints of cells are irrelevant. The range projections tend strongly to identity, by ordinary step approximation after multiplication by $\sqrt w$. We give scalar constants and multiplicities throughout.

### Theorem 1. The full angular limit

In Hilbert–Schmidt norm,
$$
\boxed{\displaystyle
 \|J_N A_N J_N^* - A\|_2=O(N^{-1}),\qquad
 (Ag)(a')=\frac{\kappa^2}{512(2\pi)^9}
       \int_{S^9}\frac{g(a)}{1-(a'\cdot a)^2}\,d\Omega_9(a).
}
\tag{3}
$$
Both operators before embedding are strictly positive in quadratic form. Convergence holds in every Schatten norm of order $p>4/3$, the sharp common range. At each finite size $A_N$ belongs to no smaller Schatten class, including the endpoint $4/3$. The limit belongs precisely to the classes $p>9/7$.

The eigenspace of degree $\ell=0,2,4,\ldots$ has eigenvalue
$$
\boxed{\displaystyle
\lambda_\ell=\frac{15\pi}{512}\frac{\ell!}{(\ell+7)!},
\qquad
\|A\|=\frac{\pi}{172032}.}
\tag{4}
$$
Thus, with $D=\sqrt{-\Delta_{S^9}+16}$,
$$
 A=\frac{15\pi}{512}
 \left[D(D^2-1)(D^2-4)(D^2-9)\right]^{-1}
 \quad\text{on }\mathcal H .
\tag{5}
$$
Each finite interval of nonzero spectrum separated at its ends has convergent spectral projections in operator norm, with the correct total multiplicities for all large $N$. The limit (3) also holds in operator norm with $A_N$ replaced by the difference quotient in (1) throughout some windows $0<s\le s_N$, $s_N\downarrow0$. No lower bound on these window sizes is used or obtained here.

The limit describes a coefficient of the **actual** finite-size collision operators. It takes the threshold limit first. In particular no exchange of the $s\downarrow0$ and $N\to\infty$ limits is implicit.

## 2. The latitude rule and its error

For two allowed points $a=a(z_m,e)$ and $a'=a(z_n,e')$, the two denominators of [the finite theorem (1)](BFSS-All-Size-Amplitude.md#1-statement-and-normalizations) satisfy
$$
T/N=(1-a'\cdot a)/2,\qquad U/N=(1+a'\cdot a)/2.
$$
Also $p=N^2 r(z_m)r(z_n)$ in that theorem. It follows that **on every grid**, in unweighted step coordinates $\sqrt w\,J_N$, the embedded kernel relative to $dz\,d\Omega_8$ is the piecewise constant sampling of
$$
 B(z',z;e',e)=c\frac{\sqrt{w(z')w(z)}}{1-(a(z',e')\cdot a(z,e))^2},
 \qquad c=\frac{\kappa^2}{512(2\pi)^9}.
\tag{6}
$$
Here sampling acts only on the two latitude coordinates, and gives zero on the unfilled half-cells. Indeed the kernel in the ordered half-sum is $\kappa^2 [r(z_m)r(z_n)]^{7/2}/[N(2\pi)^9(1-(a'\cdot a)^2)]$. The step transformation multiplies this by $N/2$. This also explains the identical-particle factor in (6).

Split $1/(1-t^2)$ as the half-sum of $1/(1\mp t)$. Consider $d=1-a'\cdot a$. With $x=e'\cdot e$ we have
$$
d\ge4r(z)r(z')(1-x),\qquad
|\partial_z d|\le \sqrt{2d}/r(z).
$$
The first inequality follows by subtracting the value at $x=1$ and the second from $|\partial_z a|=1/r(z)$ and $a\cdot\partial_z a=0$. Also $|\partial_z \sqrt w|\le C r^{3/2}$. The summand with denominator $d$ is bounded in absolute value by
$C (r(z)r(z'))^{5/2}(1-x)^{-1}$. Its derivative in $z$ is bounded by
$$
 C\left(r(z)^{1/2} r(z')^{5/2}(1-x)^{-1}
        + r(z)r(z')^2(1-x)^{-3/2}\right).
$$
The second term uses $7/2-1-3/2=1$. These are uniformly square integrable in $e,e'$ since the $S^8$ angular weight is $(1-x^2)^3$. Reflect the second point for $1+a'\cdot a$ and interchange the variables for the other derivative. Consequently (6) extends by zero at the endpoints and is Lipschitz in both latitudes with values in $L^2(S^8\times S^8)$. The fundamental theorem of calculus may first be applied away from $x=\pm1$, then the bounds used in $L^2$. The step error, including both omitted caps, is $O(h)$ in kernel norm. This proves (3).

For any fixed $N$ the error in (1) tends to zero in operator norm. Choose a positive window at each size with supremum error at most $1/N$, shrinking the windows if necessary to make them decreasing to zero. The isometries and (3) prove the last assertion about difference quotients. Spectral projection convergence for the coefficients follows by contour integration of the norm convergent resolvents away from zero and the spectrum. In particular for every fixed spatial rotation of the full ten-dimensional center-of-mass frame the commutator of the embedded scalar coefficient with pullback by that rotation has norm $O(h)$, uniformly even over the rotation group.

## 3. Positivity and the sharp common summability range

Use the positive kernels $t^{2j}$, $t=a'\cdot a$, $j\ge0$. Each is a Gram kernel of tensor powers $a^{\otimes 2j}$. For the sampled version it is convenient to transfer from the half-sum to the equal-area weights
$$
 \nu_N=\sum_{m=1}^{N-1} h w(z_m)\ d\Omega_8(e)
                 \quad \text{on the indicated latitudes}
\tag{7}
$$
by sending $f_m$ to $f_m/\sqrt{2h w(z_m)}$. In this norm the kernel is simply $c/(1-t^2)$. Use $\nu=d\Omega_9$ in the continuum. The trace of each positive polynomial operator is the total measure, uniformly bounded. All finite sums reproduce (6) in the limit, by the square-integrable bound, both for fixed $N$ and in the continuum. Vanishing of the quadratic form would force orthogonality to every even polynomial. Their restrictions are dense in the even subspace of either measure, by polynomial approximation and symmetrization. This proves strict positivity.

Uniformly in $N$ the measure (7) of a chordal ball of radius $\delta\le1$ is at most $C\delta^8$. In fact at fixed $z_m$ the allowed $e$ lie in a cap of radius at most $C\delta/r(z_m)$ if nonempty. The first coordinate restricts $z_m$ to an interval of length at most $\delta$. Thus the mass is bounded by
$$
 C\delta^8\sum_{|z_m-z_0|\le\delta/2} h/r(z_m).
$$
The sum even over the entire grid is bounded by comparison with $\int_0^{1/2}z^{-1/2}\,dz$ on each half. In the continuum the analogous bound is $C\delta^9$. The integral of $|t|^{2j}$ in any row is now at most $C(1+j)^{-4}$, using $|t|^{2j}\le\exp(-2j(1-|t|))$ and annuli about both poles. By symmetry this also bounds operator norm. Combining with the trace bound, the Schatten $p$ norm of each term is at most $C(1+j)^{-4(1-1/p)}$ for $1<p<\infty$. This is summable for $p>4/3$. Each fixed polynomial operator converges after embedding in every Schatten norm by convergence of the finitely many monomial vectors in the step representation. Thus the whole sum converges in the asserted range.

To see sharpness at fixed $N$, restrict to even $S^8$ harmonics on one latitude and its antipode with equal values. This is a closed subspace of the exchange space, also at the middle latitude. In its compression, up to a positive constant, the kernel is the sum of
$$
 \frac{1}{4r(z_m)^2(1-x)}
     \quad\text{and}\quad
 \frac{1}{1+(2z_m-1)^2+4r(z_m)^2 x}.
$$
The second is positive in quadratic form on even functions by reflecting $x$ and expanding in nonnegative powers, using integrable convergence at the middle latitude. The first has eigenvalues proportional to $\ell!/(\ell+6)!$ on even degrees by the integral below with sphere dimension eight. Their multiplicities grow as $\ell^7$. The sum of their $4/3$ powers diverges, which by the variational principle also excludes the full operator from that class.

## 4. The exact eigenvalues

On even functions it suffices to integrate $(1-t)^{-1}$. In sphere dimension $d=8$ or $9$ set $\beta=(d-2)/2$. The normalized zonal polynomial of degree $\ell$ is $P_\ell^{(\beta,\beta)}(t)/P_\ell^{(\beta,\beta)}(1)$. Averaging a harmonic over rotations fixing the pole gives its value at the pole times this polynomial, by the spherical Laplace equation and normalization. The eigenvalue is therefore
$$
\begin{split}
 |S^{d-1}|\int_{-1}^1
 \frac{(1-t^2)^\beta}{1-t}
 \frac{P_\ell^{(\beta,\beta)}(t)}{P_\ell^{(\beta,\beta)}(1)}\,dt
 &= |S^{d-1}|\frac{2^{-\ell}\ell!\,\Gamma(\beta+1)}
                         {\Gamma(\ell+\beta+1)}
       \int_{-1}^1(1-t)^{\beta-1}(1+t)^{\ell+\beta}\,dt\\
 &=|S^{d-1}|\,2^{2\beta}\Gamma(\beta)\Gamma(\beta+1)
                  \frac{\ell!}{\Gamma(\ell+2\beta+1)} .
\end{split}
$$
This uses Rodrigues' formula and $\ell$ integrations by parts. The boundary exponents are positive since $\beta>0$. At $d=9$ the constant is $480\pi^5$ before multiplication by $c=1/(16384\pi^4)$. This proves (4), hence (5) since $D$ has eigenvalues $\ell+4$. The multiplicity is
$\binom{\ell+9}{9}-\binom{\ell+7}{9}\asymp (1+\ell)^8$
with the usual zero convention. This gives the exact $9/7$ threshold. $\square$

## 5. Restoring spin and changing Lorentz frame

There is a geometric point about (3). Pullback of the scalar arguments in the new variables gives the actual angular part of the Lorentz action on a massless pair. To verify this one must identify the polarization spaces. Merely counting the additional angle would leave a momentum-dependent phase undetermined.

### Proposition 2. The covariant pair operator

Restore the total trace spin factor as in [the particle construction](BFSS-Particle-Space.md#3-the-32-charges). On massless two-particle states in eleven uncompactified dimensions with future timelike total momentum $P$, the coefficient in (3), tensored with the identity on the common $2^{16}$-dimensional spin space, intertwines the connected spin Lorentz group between total momentum fibers and all 32 supertranslations. Relative to continuum covariant state normalization the connected term $i s^{9/2}A$ is precisely the [circular Einstein matrix element](BFSS-Einstein-Tree.md#2-a-circularly-polarized-einstein-tree) and its unique supersymmetric continuation. Here covariance is a property of the limiting coefficient.

**Proof.** On the real charge label space $\mathbb R^{32}$ use the symmetric matrices
$$
\Gamma_{10}=\begin{pmatrix}1&0\\0&-1\end{pmatrix},
\qquad
\Gamma_i=\begin{pmatrix}0&\gamma_i\\\gamma_i&0\end{pmatrix}
\quad(1\le i\le9),\qquad
B(p)=\sqrt2\,(p^0 I+\Gamma(\vec p)).
$$
The ten matrices anticommute and square to one. The matrix $B$ is the charge anticommutator of [the light-front representation (6)](BFSS-Particle-Space.md#3-the-32-charges) with $p^\pm=(p^0\pm p^{10})/\sqrt2$. It transforms by congruence $B(gp)=R_g B(p)R_g^t$ under the spin Lorentz group. Indeed exponentiating $\Gamma_i\Gamma_j/2$ gives spatial rotations, and exponentiating $\Gamma_i/2$ gives boosts by congruence, as can be seen on $I,\Gamma_i$ and the remaining anticommuting matrices. Their commutators are the spin Lorentz Lie algebra and the connected simply connected group integrates it. Charge labels transform by $R_g^{-t}$.

Let $E_p$ be the quotient by the radical with metric $B(p)$. For a future null particle it has rank sixteen. On $p^+>0$ the orthonormal coordinates are given by
$$
(v,w)\longmapsto
 \sqrt{2p^+}\,v+(p^+)^{-1/2}\gamma(p_\perp)w.
\tag{8}
$$
The squared norm is exactly the form $B(p)$. Rotations transverse to the light direction act by the ordinary sixteen-dimensional spin action there. This gives the massless module of dimension $256$, with physical contents $44+84+128$ by [the one-particle decomposition](BFSS-Particle-Space.md#theorem-1-fock-representation-and-collision-operator). For completeness the orthogonal bundle $E_p$ admits a spin lift: the future cone with vertex removed retracts onto $S^9$ and has zero first and second cohomology with $\mathbb Z/2$ coefficients. Equivalently one can lift a clutching map on the simply connected equator to the double cover. The infinitesimal symmetry action lifts by the covering and integrates unambiguously along paths in the simply connected spin group. This defines the one-particle action globally. Null rotations act trivially on the fiber at a fixed null momentum, as follows also from the induced orthogonal action on the quotient in (8).

For two nonparallel future null momenta the natural map
$$
 E_P\longrightarrow E_{p_1}\oplus E_{p_2},
 \qquad v\longmapsto([v]_1,[v]_2),\qquad P=p_1+p_2
\tag{9}
$$
is an isometry by additivity of $B$, and onto by dimension. Give $E_P$ the matching orientation. The spin lift identifies the ordered tensor with the common irreducible Clifford module at $P$. The space of ordered decompositions is $S^9$ in the rest frame, and the timelike cone is contractible. Thus the lifts of (9) exist with one common sign choice. They commute with the spin Lorentz action because the possible discrepancy is a double-cover sign, continuous and one at identity. In the rest frame the action on the pair in these coordinates is consequently a **constant** spin action and rotation of $a$.

To compare to the matrix convention take $p_1=(E,Ea)$, $p_2=(E,-Ea)$ with $E=\sqrt s/2$. The isometry (9) in the two frames (8), dividing the label vectors by their common normalization in $B(P)$, is the orthogonal matrix
$$
 \begin{pmatrix}\sqrt z\,I&\sqrt{1-z}\,\gamma(e)\\
          \sqrt{1-z}\,I&-\sqrt z\,\gamma(e)\end{pmatrix}
 =
 \begin{pmatrix}\sqrt z\,I&\sqrt{1-z}\,I\\
          \sqrt{1-z}\,I&-\sqrt z\,I\end{pmatrix}
       \begin{pmatrix}I&0\\0&\gamma(e)\end{pmatrix}.
\tag{10}
$$
The first factor is exactly the inverse center and relative change of fermions. Its exterior action is a lift with at most a single constant phase: in the common complex polarization its complex determinant is $(-1)^8=1$, and the spin implementation along determinant-one complex changes has zero vacuum phase. The second lift is $1\otimes L(e)$. Thus the coordinates of (2) following untwisting are those of (9). The sign from exchanging the rows in (10) is fixed by the graded exterior permutation and [the identity $L(-e)=\Pi L(e)$](BFSS-Supersymmetric-Scattering.md#5-untwisting-the-clifford-action-and-exchange). In the common module this gives ordinary antipodal **evenness**. A longitudinal boost to total plus momentum $N$ simply rescales the two charge label blocks reciprocally and leaves the normalized isometry unchanged. This compares frames for kinematics, without asserting that such boosts act in one finite matrix system.

Finally $t=-s(1-a'\cdot a)/2$ and $u=-s(1+a'\cdot a)/2$. The ordered component $\kappa^2 s^3/(tu)$ is $4\kappa^2 s/(1-(a'\cdot a)^2)$. The spin identification above is the unique 32-charge intertwiner with this component by [the extreme-weight calculation](BFSS-Einstein-Tree.md#3-the-spin-matrix-fixed-by-one-einstein-element). Compute the continuum two-particle phase measure in the rest frame,
$$
 (2\pi)^{11}\delta^{11}(P-p_1-p_2)
   \prod_{j=1}^2 \frac{d^{10}\vec p_j}{(2\pi)^{10}2|\vec p_j|}
 \quad\longmapsto\quad
 \frac{(\sqrt s/2)^7}{8(2\pi)^9}\,d\Omega_9 .
$$
Indeed the radial measure is $r^9 dr/(4r^2)$ times $\delta(\sqrt s-2r)$. Multiplication by the ordered amplitude and the identical-particle factor $1/2$ gives exactly $s^{9/2}$ times the kernel in (3). This proves the assertion on timelike fibers, hence also on their direct integral, with the natural multiplication domain in $s$. $\square$

[Finite checks](checks/check_bfss_continuum_angles.py) test the latitude kernel, the Clifford frame change, phase-space normalization and spectral constants. No estimate here controls a fixed positive invariant energy as the matrix size goes to infinity. Neither covariance of subleading amplitudes nor closure on two particles at nonzero energy follows from this computation.
