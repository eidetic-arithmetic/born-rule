# The physical pair-coincidence harmonic

Take the threshold coefficient first. We compute its direction-dependent limit when two final BFSS particles acquire the same velocity. The pair harmonic comes entirely from the state needed to solve the first outgoing charge equation.

### Theorem 1. Collinear splitting of the production kernel

Use the [full labeled kernel](BFSS-Production-Kernel.md#theorem-1-the-coefficient-is-hilbertschmidt) with the size-two tail phase $a_{\rm tail}$ of [the Hessian convention](BFSS-Constituent-Exchange.md#3-moving-the-free-equation-to-a-pair-diagonal). In frame $i$ write the final sphere coordinates as
$$
               p=\sqrt{1-\lambda^2}\,e,\qquad r=\lambda u,
              \qquad e,u\in S^8 .
$$
Let $\mathcal K_3$ be the [binary threshold operator](BFSS-All-Size-Amplitude.md#theorem-1-all-binary-splitting-coefficients-and-all-massless-pair-amplitudes) in the single $1+2$ frame. Write $I_i(u)$ for insertion of $Y(u)$ on the near spin in frame $i$, with spectator identity. Then
$$
 \boxed{\displaystyle
 (\mathcal P f)(p,r)=C_i(f,e)+
 \frac{a_{\rm tail}\Omega}{9\sqrt3(2\pi)^{9/2}}
              I_i(u)\, i(\mathcal K_3 f)(e)+o(1).}
 \tag{1}
$$
This holds on smooth inputs, uniformly in $u$. The same formula holds for the kernel at fixed incoming direction $n$ off the other transfer zeros, with $\mathcal K_3(e,n)$ on the right. The constant $C_i$ is independent of $u$. In particular the angular average subtracted from the limiting value leaves precisely the displayed quadratic harmonic, for all spin types.

## 1. The internal flux

Use $q=-i C(\partial)$ for the internal charge with the spectator grading included, so $C(r)=d_y(r)$. The bound state is that of [OpenAI, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). The [outgoing flux (5)](BFSS-Outgoing-Pair.md#2-computing-the-solvability-conditions) gives
$$
             H(r)=\overline{a_{\rm tail}}
                 \int Y(w)^* C(w)(r\cdot w)\,d\Omega(w).
$$
The positive sign uses $-\int\rho'=1$. The free charge equation on $|y|^{-11}P_2(y)$ with $P_2(y)=|y|^2 Y(\widehat y)$ gives
$$
             11 C(y)P_2(y)=|y|^2 C(\partial)P_2(y).
$$
Thus $Y(w)^* C(w)$ is linear on the sphere. By the second moment,
$$
             M(r)=H(r) C(r)^{-1}
                   =\overline{a_{\rm tail}}\,\frac{\Omega}{9}
                               Y(\widehat r)^* .
 \tag{2}
$$
This is exactly the state coefficient in the outgoing comparison, including its sign. It agrees with [the threshold transform phase](BFSS-Threshold-Transform.md#corollary-3-the-phases-of-the-first-spectral-density).

## 2. Projection on the external elastic amplitude

First use degrees at least four on input. In [the full formula](BFSS-Full-Production.md#1-formula) all terms except the $\Phi M$ term in $P_{\rm state}$ have a direction-independent limit in this frame. Here are details concerning singularities. The independent-axis Fourier terms have a bounded tail transform and at most inverse-square transfer size. The transfer in an active pair is proportional to $b_j-\sqrt{2/3}\,n$ for one final particle $j$, and the initial tail frequency is proportional to $b_l+\sqrt{2/3}\,n/2$ for another, by [the Jacobi calculation](BFSS-Production.md#4-fourier-evaluation). The local terms have the bounds of [the kernel theorem, Section 4](BFSS-Production-Kernel.md#4-the-norm-estimate), in particular direct powers at most six up to logarithms and crossed logarithms. For fixed distinct frequencies all these factors are continuous, and at a single pair coincidence the relative directions of the other two frames remain defined. In integrating over $n$ these bounds are uniformly integrable. Indeed a ball of radius $b$ about any translate on the eight-sphere has area $O(b^8)$, so even the sixth inverse power with a logarithm has a uniformly small integral on small caps. The other tail factors are bounded and their exceptional sets are null. This proves the assertion by removing small caps then using ordinary continuity. The same estimates apply when projecting out finitely many incoming harmonics. In the state term the outside charge $d_3$ reduces to the spectator charge at the limit. Its difference is $O(\lambda)$.

To identify the pairing multiplying (2), use the forward charge identity for the elastic output against smooth binary $h$. The incident source is the same matched $F$ as in the production formula. In the outgoing binary transform the old binary lift can replace the full wave at cost $o(k^9)$ in this pairing. Indeed its charge defect on $h,dh$ has norm with weight $1+k\langle X\rangle$ of order $k^{7/2}$ by [the source estimates](BFSS-Three-Color-Source.md#2-which-parts-of-the-source-reach-other-channels) and their annular proof (at infinity (13) of the lift gives at least $s^{-2}$ before this weight). The matched defect costs $O(k^{13/2})$ in the same norm. The resolvent correction is bounded by their product by [the two weighted forms](BFSS-Production.md#2-test-from-the-three-particle-side). Thus $i\mathcal K_3$ is obtained by pairing $F_{10}$ against the initial scalar fast line times $\Phi$ and the binary free unit extension, with the same two charge placements and $-2\pi i$ as in the production formula. For the limit the binary test wave on $R$ costs at most $C k^{-1}\min(s^{9/2},s^{1/2})$ by the coefficient bounds and the ball estimate, $s=kR$. With the matched source and the outside $k$ this gives powers $2,-1$ after extracting $k^9$ at the two radial ends. At bounded scaled radii the internal tails are summable by the strengthened source estimate, and at bounded internal radius the old wave tends to the asserted product. This proves the identification. Its kernel equality away from transfer zeros follows by the same homogeneous Fourier evaluation as for the state term.

The outgoing extension uses $(2\pi)^{-9}$ instead of $(2\pi)^{-9/2}$. In labeled norm the physical chart uses $\sqrt3$ times the local test; returning the result to the three labeled copies divides the resulting single-chart pairing coefficient by three. Equivalently the adjoint of the conversion sends a local function to $1/\sqrt3$ times each translated copy. Together with the conjugation on the bra in (2) this proves (1) on the high input space.

Finally use [finite Clifford recovery (9)](BFSS-Full-Production.md#5-all-incident-polarizations-and-harmonics). At $r=0$ each outgoing product of charges acts on the spectator alone and passes through $I_i(u)$ because the inserted vector is even. The binary coefficient intertwines the input and spectator products by the exact charge identity. Consequently the same inverse average recovers exactly $\mathcal K_3$ on the right of (1). The finite-rank input corrections are smooth and satisfy the preceding integration bounds. This proves the theorem. $\square$

## 3. The real gravitational test

Restore the center spin. At the [orthogonal circular configuration](BFSS-Five-Gravitons.md#theorem-1-a-nonzero-production-operator-for-the-einstein-tree) take $a_{\rm tail}<0$ as in the [projected tree comparison](BFSS-Production.md#theorem-2-the-einstein-production-coefficient-on-these-tests). Divide the full labeled kernel by $i(2/9)^{9/4}/(8\sqrt6(2\pi)^{14})$. Its limit is
$$
                          \frac{243}{20}\kappa^3 e^{2i\phi}.
$$
Indeed the four-point coefficient in this normalization before division is $i(2/3)^{9/2}\mathcal M_4/(8(2\pi)^9)$ for the elastic kernel. By [the normalized cubic (5)](BFSS-Cubic-Sewing.md#2-normalization-from-the-physical-ground-state), the second harmonic from the insertion in (1), before $1/\sqrt3$, is the harmonic part of $-\sqrt2\,\tau_3\mathcal V_3/r^2$, where $\tau_3=2^{-9/4}/(4(2\pi)^5)$ and the quadratic numerator is extended from the null cone. Any quadratic ambiguity proportional to $r^2$ contributes only to the constant. The multipliers therefore give precisely the harmonic of $\mathcal V_3\mathcal M_4/(-2r^2)$ after division. The denominator is the squared total momentum of the final pair. The [circular contraction](BFSS-Five-Gravitons.md#1-a-residue-with-no-unknown-regular-contribution-to-the-limit) evaluates it as displayed. The possible constant vanishes because rotations of the approach plane fix the remaining momenta and four polarizations at coincidence while the fifth polarization carries weight two. Reversing the size-two state sign reverses this odd-point answer. The calculation takes the collinear limit of the threshold coefficient, without asserting uniformity for simultaneous limits in $k$ and $\lambda$.

[Finite checks](checks/check_bfss_collinear_production.py) cover the phase normalization and moment powers.
