# A real production test at longitudinal size three

The [normalized bound-state tail](BFSS-Cubic-Sewing.md#2-normalization-from-the-physical-ground-state) and [physical four-particle coefficient](BFSS-All-Size-Amplitude.md#theorem-1-all-binary-splitting-coefficients-and-all-massless-pair-amplitudes) fix a nonzero angular discontinuity of the Einstein production tree. It occurs at a real final-state pair coincidence. The amplitude stays finite in this test. Its dependence on the direction from which the particles separate detects the coupling.

### Theorem 1. A nonzero production operator for the Einstein tree

Use the [Einstein convention](BFSS-Einstein-Polarizations.md#theorem-1-equality-with-the-einstein-vertices) with $\kappa^2=16\pi^5$. Take incoming plus momenta $(1,2)$ and outgoing $(1,1,1)$, zero total transverse momentum and energy $k^2/2$. Use ordinary incoming area on $S^8$ and quotient outgoing area $d\Omega_{17}/6$ on symmetric data. The connected five-graviton Einstein tree between energy fibers is
$$
 k^{27/2}\mathcal P,\qquad
 \mathcal P=\frac{i(2/9)^{9/4}}{8(2\pi)^{14}}\,\mathcal M_5\big|_{k=1},
 \tag{1}
$$
as a kernel with the momentum deltas removed. It is nonzero and Hilbert–Schmidt. In particular its squared norm on a suitable fixed packet is a strictly positive constant times $k^{27}$.

Here is an explicit value in a limiting family of **real momenta**. At $k=1$ let $a,b$ be orthogonal transverse vectors of squared length $2/3$. Choose an orthonormal pair $u,v$ perpendicular to both. Put
$$
 e=(u+i v)/\sqrt2,\quad n=u\cos\phi+v\sin\phi,\quad
 b_\rho=\sqrt{1-2\rho^2}\,b .
$$
The transverse momenta in physical in/out order are
$$
       (a,-a)\ \longrightarrow\
      (b_\rho,-b_\rho/2+\rho n,-b_\rho/2-\rho n).
$$
Use the same circular graviton from a further orthogonal two-plane on all four first legs in physical polarization convention. Use $h(E)$ on the last leg in the all-incoming tensor, with $E=(0,e\cdot p_{5\perp},e)$ using the physical outgoing momentum. Then
$$
           \boxed{\displaystyle
        \mathcal M_5=\frac{243}{20}\kappa^3 e^{2i\phi}
                          +O(\rho) .}
 \tag{2}
$$
In particular two orthogonal approach directions give opposite answers.

## 1. A residue with no unknown regular contribution to the limit

All momenta are null with $p^-=p_\perp^2/(2p^+)$. The displayed path conserves energy since $3 b_\rho^2/4+\rho^2=1/2$. At zero the only singular pair invariant is $(p_4+p_5)^2$. To calculate its residue replace $\rho n$ by a vector $d$ in the complexified $u,v$ plane and $\rho^2$ by $d^2$. Then $(p_4+p_5)^2=-4d^2$. At $d^2=0$ the parent has plus two and transverse momentum $-b$.

Use the elementary simple-pole rule for the Einstein tree. Cutting the internal edge gives the two on-shell trees contracted over gravitons, with denominator the squared momentum in mostly plus convention as in [cubic sewing (3)](BFSS-Cubic-Sewing.md#theorem-1-cubic-normalization-and-sewing). Indeed the diagrams containing the edge group into the two amputated currents on its ends. At the pole the linear gauge identities annihilate longitudinal polarizations and the trace subtraction in the harmonic-gauge propagator is exactly that of the transverse traceless projector in nine dimensions. The remaining diagrams are regular. This argument only uses the pole, so no off-shell extension of the matrix tail is required.

Write $z$ for the circular vector on leg four in the all-incoming convention. On the cubic side the other two momenta also have no component in its plane. Thus $z\cdot E=0$ and the only surviving term of [the cubic formula](BFSS-Einstein-Polarizations.md#theorem-1-equality-with-the-einstein-vertices) with parent vector $Z$ is
$$
     2\kappa (Z\cdot z)^2(E\cdot p_4)^2
      =8\kappa (Z\cdot z)^2(e\cdot d)^2 .
$$
The physical contraction inserts $h(z)$ on the four-point side since $z$ is null and transverse to the parent. The remaining circular tree is $\kappa^2 s^3/(tu)$ with $(s,t,u)=(3,-4/3,-5/3)$, hence $243\kappa^2/20$. Both factors are fixed by the two matrix results cited above.

Consequently the difference
$$
      \mathcal M_5-
         2\kappa\frac{(e\cdot d)^2}{d^2}\frac{243\kappa^2}{20}
$$
is analytic near zero on this plane. Indeed after multiplying by $d^2$ the numerator vanishes on both complex lines of the reduced quadric, so is divisible by their product. The regular difference has zero constant term by rotations in the plane. At zero the entire remaining configuration is fixed by those rotations while the test polarization carries weight two. This proves (2), uniformly in angle. More generally the same limit is forced for a rotation-equivariant meromorphic completion with this simple residue and no other local singularity. A regular contact interaction cannot remove it.

## 2. Normalization and integrability

In the [discrete longitudinal normalization](BFSS-Einstein-Tree.md#4-from-the-ordered-amplitude-to-a-collision-operator), five legs divide $i(2\pi)^{11}$ by $8(2\pi)^{25}$. The unitary square roots of the two Jacobi Jacobians multiply to $(2/3)^{9/4}(1/3)^{9/4}$. The energy densities are $k^7,k^{16}$, giving $k^{23/2}$ together. Uniform eleven-momentum scaling by $k$ followed by a longitudinal boost restoring plus momenta scales transverse components by $k$ and minus components by $k^2$. The polarization frames with zero plus transform accordingly. The two-derivative tree scales by $k^2$ since the number of internal propagators is one less than the number of vertices. This proves (1). In full labeled outgoing norm divide the kernel by $\sqrt6$.

For integrability use harmonic gauge at unit energy. The numerators are bounded in transverse polarization frames on the compact spheres. A tree has at most two propagators, each a pair invariant. The incoming pair invariant is constant. Each other absolute invariant is the product of the two plus momenta times the squared norm of a velocity difference. For fixed incoming data each difference is a translate of a surjective linear projection of the outgoing relative eighteen-vector to nine dimensions. Its density on the unit sphere is bounded uniformly, by the ball density proportional to $(1-|x|^2)^{7/2}$ after a fixed linear change. Thus every single inverse invariant lies uniformly in $L^4$ since $8<9$. Hölder gives the square integral even for products, and also justifies the ordinary boundary values by domination. Formula (2) gives a nonzero smooth kernel on an open set off collisions. Localized packets there, symmetrized in the output, give the assertion. $\square$

## 3. The outstanding physical identification

This computes a gravity tree and a compulsory residue for any completion with the stated factorization. The [physical breakup estimate](BFSS-Breakup-Bound.md#theorem-3-a-rate-independent-of-the-threshold-transform-power) does not yet show that the BFSS block has such a continuation, that lower powers vanish, or that its leading coefficient is this tree. A particularly specific test for a future matrix calculation is the second angular Fourier coefficient in (2) after removal of the factor in (1). Even weak convergence on packets would require a separate estimate to rule out probability concentrating at coincidences.

[Exact checks](checks/check_bfss_five_gravitons.py) cover conservation, invariants, the polarization contraction and powers.
