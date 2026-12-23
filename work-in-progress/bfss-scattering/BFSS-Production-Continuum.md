# The five-particle production tree on the full longitudinal simplex

We take the same invariant energy $s=Nk^2$ as in [the physical four-point limit](BFSS-Continuum-Angles.md). We prove a continuum theorem for the normalized **tree operators**, including all soft fractions and all angles. Identification with the physical BFSS leading coefficient is used only at [size three](BFSS-Einstein-Production.md). Section 4 states the precise remaining dynamical hypothesis for the physical limit.

## 1. Spaces and normalization

Use [ordered quotient norms](BFSS-Binary-Collisions.md#1-labels-phases-and-normalization) on the positive longitudinal labels summing to $N$, with factors $1/2!$ and $1/3!$ in the two measures. Include the finite spin spaces, with graded permutations. Set
$$
 x=m/N,\qquad z_i=n_i/N,\qquad \sum_i z_i=1,\qquad
 F=x(1-x)z_1z_2z_3 .
$$
Use ordinary angular area on $S^8$ and $S^{17}$. For $b=2,3$ identify the varying relative hyperplanes with the fixed sum-zero hyperplane in $\mathbb R^b$ by the shortest rotation carrying $(1,\ldots,1)/\sqrt b$ to the square-root fraction vector, identity on their common perpendicular. This rotation is permutation equivariant, smooth with bounded derivatives in the square roots, and its angle never reaches $\pi/2$. Use the corresponding orthogonal Jacobi change for spins, or keep all external spin indices. Write $e\in S^8$ for the input and $u=(u_1,u_2,u_3)$ for the rotated output, with $u_i\in\mathbb R^9$, $\sum\sqrt{z_i}u_i=0$, $\sum |u_i|^2=1$.

Use light-front coordinates $(p^+,p^-,p_\perp)$ at total momentum $(1,1/2,0)$. The two physical incoming momenta and three outgoing momenta are
$$
  (x,(1-x)/2,\sqrt{x(1-x)}e),\quad
  (1-x,x/2,-\sqrt{x(1-x)}e),\quad
  (z_i,|u_i|^2/2,\sqrt{z_i}u_i).
$$
Let $\mathcal M_5$ be the [supergravity tree](BFSS-Five-Point-Tree.md) in these frames, including all spin components. The formal tree proof there uses only nonzero external plus components and momentum conservation, hence applies at these fractions. The graviton entries are the Einstein tree. Define
$$
    K(z,x;u,e)=\frac{i}{2^{5/2}(2\pi)^{14}}
                           F^{7/4}\mathcal M_5 .                    \tag{1}
$$
Write $\mathcal T$ for this kernel with measures $dx\,d\Omega_8/2$ and $dz_1dz_2\,d\Omega_{17}/6$ on the open interval and simplex, restricted to exchange-covariant data. The notation in (1) always uses the fixed sphere coordinates for comparing different fractions.

### Theorem 1. All labels and the continuum limit

The discrete connected production tree between energy fibers is $s^{27/4}\mathcal T_N$, where $\mathcal T_N$ has ordered kernel $N^{-3/2}K$ sampled at the positive fractions. There are step isometries $J_{b,N}$ into the above continuum spaces for which
$$
 \boxed{\displaystyle
   \|J_{3,N}\mathcal T_N J_{2,N}^*-\mathcal T\|_{\rm HS}=O(N^{-1}).}
 \tag{2}
$$
In particular the corresponding probability coefficients converge in trace norm at the same rate. The limiting operator is nonzero, as is every $\mathcal T_N$ for $N\ge3$. There are no angular or longitudinal cutoffs.

**Normalization.** For $b$ labels of sum $N$, the relative momentum Jacobian at fixed total momentum is $(\prod m_i/N)^{9/2}$ by mass weighting and orthogonal separation of the center. The two half-density Jacobians together give $(N^3 F)^{9/4}$. External state conversion gives $2^{-5/2}(N^5 F)^{-1/2}$, and the Fourier convention contributes $(2\pi)^{-14}$ as in [the five-graviton calculation](BFSS-Five-Gravitons.md#2-normalization-and-integrability). The angular energy densities give $k^{23/2}=(s/N)^{23/4}$. Uniform scaling by $\sqrt s$ followed by the longitudinal boost restoring plus sum $N$ contributes $s$ by homogeneity of the tree. The product is precisely $s^{27/4}N^{-3/2}$ times (1). At size three the sole outgoing triple has quotient measure $1/6$, so the full labeled output divides this kernel by $\sqrt6$, as in the physical theorem.

## 2. Two simultaneous denominators

All constants below can be chosen independent of the fractions. Let $\|\cdot\|_{\rm ang}$ denote square mean in **both** angles using the finite-dimensional matrix norm. We prove
$$
       \|K\|_{\rm ang}\le C F^{3/4},\qquad
       \|\nabla_{x,z} K\|_{\rm ang}\le C F^{-1/4}.                  \tag{3}
$$

**Numerators.** Use the covariant gauges with simple propagators in [the tree proof](BFSS-Five-Point-Tree.md#2-denominators-and-weights). All external momenta are bounded. External representatives can be chosen bounded with first derivatives $O(F^{-1})$. Here are details to avoid spurious soft powers from a null gauge. For any external fraction $y$ write the momentum as $(y,|v|^2/2,\sqrt y\,v)$, so $|v|\le1$ and all first derivatives of $v$ cost $O(F^{-1/2})$. From a transverse unit vector $b$ start with $(0,b\cdot v/\sqrt y,b)$ and subtract the momentum times the ratio of time components. This preserves the physical class and gives a spatial unit polarization. The entries involve constants and products of two components of $(\sqrt y,v)$ divided by $y+|v|^2/2$. Differentiation costs $O(F^{-1})$ since the vector length is at least $\sqrt y$. Tensor and form polarizations obey the same bounds. The free spinor on the null orbit in front coordinates is obtained from the reference spinor by the longitudinal square-root scaling and the null rotation linear in $v/\sqrt y$, thus has components linear in $\sqrt y,v$ in a constant spin basis. Combine with the gauge-adjusted vector for the vector spinor, retaining the fixed gamma-traceless subspace. This changes the external representative by a free gauge term. The tree Ward identity permits this choice before estimating individual diagrams. The internal numerators are polynomial in sums of momenta. This proves the asserted bounds, including the spin frame changes.

**Denominators.** Apart from the incoming invariant of absolute value one, each propagator square in absolute value is the squared length of one of the affine nine-vectors
$$
  V_{i,x}=\sqrt{x}\,u_i-\sqrt{z_i(1-x)}\,e,\qquad
  V_{i,1-x}=\sqrt{1-x}\,u_i+\sqrt{z_i x}\,e,\qquad
  W_i=\sqrt{z_j}u_l-\sqrt{z_l}u_j .
$$
Their parameter derivatives cost at most $C F^{-1/2}$. Hold $e$ fixed. The linear parts have rows in the two-dimensional relative color plane, tensored with the identity in nine dimensions. Their lengths are at most one. For two denominators in one diagram the **squared area** of the row pair is
$$
 \begin{array}{c|c}
 V_{i,x}, V_{j,1-x}\ (i\ne j) & x(1-x)z_l\\
 W_i,V_{i,x} & x(1-z_i)^2\\
 W_i,V_{i,1-x} & (1-x)(1-z_i)^2 .
 \end{array}                                                     \tag{4}
$$
Indeed the Gram matrix of the projections of the three coordinate vectors is $\delta_{ij}-\sqrt{z_i z_j}$. The row of $W_i$ is orthogonal to the projected $i$th row. Disjoint pairs of legs exhaust the list, allowing also a single $W_i$ with the incoming invariant. Thus every area is at least $\sqrt F$ and every single row length is at least $\sqrt F$.

Rotate the two color coordinates so the two affine vectors are $A v+a$ and $B w+C v+b$, where $(v,w)\in S^{17}$ and $A,B>0$ with $AB$ equal to the area. For $0\le l,m\le3$,
$$
   \||A v+a|^{-l}|B w+C v+b|^{-m}\|_{\rm ang}
                            \le C_0 A^{-l} B^{-m}.                \tag{5}
$$
Indeed conditional on $v$, $w$ is uniform on the eight-sphere of radius $\rho=\sqrt{1-|v|^2}$. Its translated inverse $2m$ moment costs at most $C(B\rho)^{-2m}$ by the spherical cap bound since $2m<8$. The marginal in $v$ is proportional to $\rho^7\,dv$, leaving a bounded density since $7-2m\ge1$. Integration in the nine-ball is bounded after removing $A^{-2l}$, since $2l<9$. The single-row case uses $m=0$.

For the tree itself (5) costs at most $C F^{-1}$, giving the first bound of (3). A derivative on a denominator raises one exponent to three and costs $C F^{-1/2}$, giving at most $C F^{-2}$ before the weight in (1). A numerator derivative or logarithmic derivative of the weight costs $C F^{-1}$ on top of the original denominator estimate. This gives (3). To justify differentiation along interior segments one can replace inverse squares by $(|V|^2+\epsilon)^{-1}$ in the chosen diagrams. All estimates are uniform and the regularized kernels converge in angular norm at each interior point by domination, so the integrated derivative bound passes to the limit.

## 3. Embedding and convergence

Write $h=1/N$. Take intervals of radius $h/2$ about the interior binary lattice points. For triples use the Euclidean Voronoi cells of the **whole** affine lattice $\sum z_i=1$, $z_i\in h\mathbb Z$, retaining the centers with all coordinates positive. Their area in $dz_1dz_2$ is $h^2$ by the fundamental parallelogram, and each coordinate displacement is at most $2h/3$ since the differences of displacements are bounded by $h$ by the nearest-neighbor inequalities. These cells lie in the simplex and respect permutations. Define $J_{b,N}$ by making each angular function constant on its cell with multiplier $h^{-(b-1)/2}$ and extending by zero on the gaps. These maps preserve the quotient norms and their range projections converge strongly to the identity by step approximation. The embedded kernel is exactly the sampling of (1) on the cells, zero elsewhere.

On retained cells every fraction stays comparable to its center value along the segment to the center. By (3) the pointwise angular norm error is at most $C h F^{-1/4}$. Its square integrates to $O(h^2)$ by the beta and Dirichlet integrals with all exponents $-1/2$. Every omitted point has some fraction $O(h)$. By (3) the squared error there integrates to $O(h^{5/2})$. This proves (2). The trace norm conclusion follows by expanding the difference of the two squares and applying the Hilbert–Schmidt product inequality.

For nonvanishing fix **any** positive external fractions. Make a final pair collinear with fractions fixed, leaving a generic noncollinear two-to-two configuration with the merged particle. The only singular diagram denominator there is the final pair invariant, proportional to the squared relative momentum of that pair. By [cubic sewing (1)–(2)](BFSS-Cubic-Sewing.md#1-the-formulas) its numerator on the null divisor is a nonzero multiple of the relative traceless quadratic spin insertion on the merged tensor times the four-point amplitude. The latter is invertible as a map of two-particle spins at generic real angles by the same formula. Locally the difference after extending this numerator off the divisor is divisible by the pair square. Indeed one may solve for the spectator radius analytically near the nonzero radius, and the reduced null quadric in the nine remaining variables has principal ideal generated by its square form. Thus the regular terms have a direction-independent limit while the displayed insertion divided by the pair square has a nonzero second harmonic. This proves nonvanishing on an open set, including on gravitons by using a nonzero four-graviton contraction and the cubic graviton formula (the traceless squares span the merged graviton space). Symmetric packets detect it by summing the ordered test over permutations since the kernel is already covariant. This completes Theorem 1. $\square$

## 4. Order of limits for matrix scattering

Let $B_N(k)$ be the actual two-to-three massless block, choosing particle phases consistently with the comparison. Suppose for each fixed $N$ one proves
$$
     \lim_{s\downarrow0}
       \|s^{-27/4} B_N(\sqrt{s/N})-\mathcal T_N\|_{\rm op}=0 .    \tag{6}
$$
Then the iterated limit of the embedded rescaled blocks is $\mathcal T$ in operator norm. Moreover there exist windows $0<s\le s_N$ with $s_N\downarrow0$ on which the error from $\mathcal T$ is $O(1/N)$ in operator norm, in the essential sense. Choose the window at each size to make the error in (6) at most $1/N$ and apply (2). This deduction requires no estimates on the constants as $N$ grows. It gives neither a lower bound on the window size nor a limit at fixed positive $s$. A Hilbert–Schmidt conclusion for the actual blocks would require more than (6).

The outstanding step is (6) beyond size three. Even the [all-size elastic limit](BFSS-Continuum-Angles.md#theorem-1-the-full-angular-limit) cannot determine (6) by unitarity alone. This distinction matters because higher multiplicities are open at the same threshold.

[Checks](checks/check_bfss_production_continuum.py) verify the area identities, cell geometry and normalization.
