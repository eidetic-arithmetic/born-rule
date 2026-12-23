# Resolving a three-color collision source on its energy shell

We study the elastic compression of the relative SU(3) collision operator to the massless $1+2$ channel. It acts on the full spinor sphere, since the two sizes differ. The compression can lose probability to breakup. We reduce its first nonlocal threshold terms to an explicitly normalized free three-particle problem. The error estimates are in angular operator norm.

## 1. The stationary formula in charge variables

Write $H=Q^2$ for the physical operator at size three, with $Q=Q_{v_0}$, and let $h=D^2=p_c^2/2$ with $D=D_{v_0}$. Use [the actual cut lift $I$](BFSS-Three-Color-Lift.md#7-the-physical-cutoff-and-its-source) and $Z=QI-ID$. For the energy sphere $E=k^2/2$, let $\Gamma_k^*$ be [the extension (1)](BFSS-On-Shell.md#1-energy-normalization-and-statement), now on all of $\mathcal A=L^2(S^8,d\Omega;\mathcal S)$. Use
$$
d(n)=\theta(\gamma(n)v_0),\quad d^2=1/2,\qquad D\Gamma_k^*=k\Gamma_k^* d,\qquad
F_k=(I\Gamma_k^*)^* Z\Gamma_k^*,\quad G_k=Z\Gamma_k^* .
$$
Write $\{d,F\}=dF+Fd$. For a scaled charge $B$ and an angular source map $G$ define
$$
\begin{split}
R_B&=(B^2-1/2-i0)^{-1},\\
\mathcal L_B(G)&=\tfrac12 G^*R_B G+dG^*R_B Gd+
              dG^* B R_B G+G^* B R_B Gd .
\end{split}
\tag{1}
$$
Bilinear versions use different left and right sources. The resolvents in these formulas are paired between dilation graph vectors.

### Proposition 1. Elastic block

There is a norm-continuous representative at all sufficiently small $k>0$ of the $1+2$ to $1+2$ massless collision block. It satisfies
$$
S_{12}(k)-1=-2\pi i\left(k\{d,F_k\}-\mathcal L_{Q/k}(G_k)\right).
\tag{2}
$$

**Proof.** The asymptotic identification is the same as in [the cluster scattering theorem](BFSS-Cluster-Wave-Operators.md#theorem-1-scattering-states). Indeed $L-L^0$ on the internal zero state costs $O(R^{-1})$ by the first internal moment, omitted internal tails have vanishing norm, and all other lift coefficients tend to zero by (3) of [the lift theorem](BFSS-Three-Color-Lift.md#theorem-1-cancellation-through-weight-five), after integrating up to $w\lesssim R$. The free derivatives of a smooth compact momentum packet have bounded norms and escape every compact center region as $|t|\to\infty$.

In the large tube the coefficient of $d_0$ center derivatives in $Z$ costs $C R^{d_0-11/2}$ for $d_0\le3$ in internal and normal norm, by [the residual estimates](BFSS-Three-Color-Lift.md#6-one-physical-dilation-and-the-unexpanded-residual). Thus the slowest coefficient decay is $R^{-5/2}$. The Hamiltonian source
$$
HI-Ih=QZ+ZD
$$
has coefficients decaying at least as $R^{-2}$. In fact the fast charge costs $C\sqrt R$ in the controlled oscillator words, internal derivatives and brackets cost at most the same by $w\lesssim R$, and center differentiation of coefficients preserves the estimates. The same bounds hold after one physical dilation on the coefficients by the word bounds with a dilation in that proof. Cutoffs are smooth with bounded coefficients at finite radius. This also shows that Schwartz inputs of $I$ lie in the Hamiltonian domain, by the charge domain criterion twice. On a compact interval of $k>0$ the [annular estimate (3)](BFSS-On-Shell.md#2-bounds-on-spherical-waves-and-the-source) gives annular norm $O(R^{1/2})$ for the free extension with fixed derivatives, and at most one additional $R$ for a dilation. Consequently the Hamiltonian source on the sphere is continuous into the dilation graph, by dyadic truncation, and also has a first position moment in norm. The lifted wave divided by $1+|X|$ is bounded in norm. All these bounds are locally uniform. The time Cook integral for the Hamiltonian source on smooth annular packets converges by $R^{-2}$ decay and nonstationary phase in a small velocity ball.

The [Duhamel and Plancherel proof of the stationary formula](BFSS-On-Shell.md#3-exact-stationary-identity) therefore applies to this block, using [the general boundary bound](BFSS-Threshold-Boundary.md#theorem-1-boundary-comparison). It only uses the isometry and intertwining of this one channel. Substitute $QG_k+kG_kd$ for the Hamiltonian source. Moving the first $Q$ in the direct pairing onto $I\Gamma_k^*$ gives $G_k^*G_k+k\{d,F_k\}$. This integration by parts is valid by a large radial cutoff: its derivative costs $C/R$ and the two annular norms cost $C R^{1/2}$ and $C R^{1/2-5/2}$. In the resolvent pairing the two outside charges give
$$
Q(H-E-i0)^{-1}Q=1+E(H-E-i0)^{-1}.
$$
This follows first off the axis and then by the weighted bounds. The first term cancels $G_k^*G_k$. The remaining four terms give exactly (1)–(2). The boundary with $B R_B$ is a linear combination of the two charge resolvents at $\pm1/\sqrt2$ with the respective half-plane signs. $\square$

## 2. Which parts of the source reach other channels?

Put $P_{\ge l}$ for projection onto ordinary harmonics of degree at least $l$ componentwise. The first conclusion is
$$
\begin{split}
\|\langle A\rangle G_k\|&\le C k^{7/2},\\
\|\langle A\rangle G_k P_{\ge1}\|&\le C k^{9/2}(1+|\log k|)^{1/2},\\
\|\langle A\rangle G_k P_{\ge2}\|&\le C k^{9/2}.
\end{split}
\tag{3}
$$
Indeed for vanishing order $l=0,1,2$ the extension with $j$ derivatives at $R\le1/k$ costs pointwise $C k^{7/2+l} R^{l-j}$ by Taylor orthogonality. Thus the source bound on a dyadic shell in norm is $C k^{7/2+l} R^{l-1}$. For $R\ge1/k$ the bound from (3) of the on-shell estimate cited above, including one dilation, is $C k^{9/2}(kR)^{j-4}$, summable since $j\le3$. These bounds include the compact cutoff terms. The physical radius and $R$ are comparable here. For $l=2$, after scaling by $k^{-9/2}$ the two tails $kR<\delta$ and $kR>\delta^{-1}$ have norm $O(\delta)$ uniformly as $k\downarrow0$.

Decompose $G_k$ on $P_{\ge2}$ using [the cutoff formula (16)](BFSS-Three-Color-Lift.md#7-the-physical-cutoff-and-its-source). After division by $k^{9/2}$ its only part that contributes to (1) in the limit is
$$
k^{-9/2} Z_{\rm edge}\Gamma_k^*,\qquad
 Z_{\rm edge}=[q_{v_0}+D,\zeta]L\Phi
\tag{4}
$$
with the same physical cutoffs. To prove this first take $\delta\le kR\le\delta^{-1}$ smoothly, at fixed $\delta>0$. The projected part of the interior residual is smaller by $O_\delta(k^{1/2})$ by (13) of the lift paper, and the error in the cutoff formula gains $O_\delta(k^{13/20})$. For the complementary part $C_k$ after scaling, we have for fixed nonreal $z$
$$
\|(Q/k-z)^{-1} C_k\|\longrightarrow0 .
\tag{5}
$$
Test against unit vectors by duality. The adjoint resolvent gives a vector of bounded norm and charge norm $O_z(k)$. Localize to a slightly larger tube and the enlarged scaled annulus with gradients $O_\delta(k)$. Its fast complement has norm $O_{\delta,z}(k^{3/2})$ by [the projection estimate](BFSS-Uniform-Projection.md#theorem-1-uniform-projection), for the very same $L$. In the pairing use the full fiber residual orthogonal to $L$; normal cutoffs can be inserted on the localized resolvent input, and normal tails of the residual are negligible by its oscillator moments. This proves (5). All these split sources have the uniform dilation graph bound after scaling, by the individual estimates in (13) and the smooth section bounds. The same holds with smooth cutoffs in $kR$. Thus the uniform boundary continuity of [the scaled real-energy theorem](BFSS-Threshold-Boundary.md#5-weighted-boundary-values) lets us first compare at a fixed imaginary height, then send that height to zero, on either side of the pairing. Finally let $\delta\downarrow0$ using the two tails from (3). This proves the assertion concerning (4) in operator norm. In particular a fast component of comparable unweighted norm has not been discarded on the basis of that norm.

## 3. Three free constituents and the source on a labeled pair

Use the trace metric on the plane of three labeled positions with zero total. Write cyclically
$$
c_i=\sqrt{2/3}\,(x_i-(x_j+x_l)/2),\qquad
 y_i=(x_j-x_l)/\sqrt2,\qquad (i,j,l)=(1,2,3),(2,3,1),(3,1,2).
$$
These are orthonormal Jacobi coordinates for the two relative directions in color. The same real orthogonal changes act on the two copies of the sixteen slow Clifford generators, implemented by the exterior action in [the particle-space construction](BFSS-Particle-Space.md#2-proof-of-the-factorization). In each frame use the $c_i$ factor first and the $y_i$ factor second in graded notation. Write $B_0=D_{c_i}+D_{y_i}$ for the free relative three-body charge in this common space. Its square is $h_0=-\tfrac12(\Delta_{c_i}+\Delta_{y_i})$. We continue to use $v_0$ for its label.

Let
$$
\tau(y)=a\,|y|^{-9}Y(\widehat y),\qquad |a|^2=1890\sqrt2
$$
be the spinor tail of [the two-body absolute law](BFSS-Bound-State-Tail.md#theorem-1-absolute-tail-and-sharp-moment). Here $Y(\widehat y)$ is its unit angular singlet, distinct from the internal tuple $Y$ of the lift. Away from $y=0$, $D_y\tau=0$ for every real label. For a direct proof take a smooth exchange test on a fixed center annulus, dilate it unitarily to scale $R$, and pair its [third-order charge lift](BFSS-Unequal-Separations.md#theorem-1-third-order-decay-in-the-minimum-separation) against $Q_{\rm int}\Phi=0$. Its charge defect is $O(R^{-3})$ in norm and replacing the lift on the free charge input by the scalar lift costs $O(R^{-2})$. The test lifts are supported on a physical shell comparable to $R$, where $\Phi$ has norm $O(R^{-9/2})$. Multiplication by $R^{11/2}$ and (1) of the tail theorem now give the free charge equation on the original annulus. Exchange covariance extends the identity to all tests off zero.

For $f\in P_{\ge2}\mathcal A$ define
$$
\begin{split}
U_i f &= (\Gamma_1^*f)(c_i)\ \widehat\otimes\ \tau(y_i),\\
\chi_i &=\zeta(|y_i|/|c_i|),\qquad
 g_i f=[B_0,\chi_i] U_i f,\qquad
 \mathcal G f=3^{-1/2}\sum_{i=1}^3 g_i f .
\end{split}
\tag{6}
$$
The $U_i$ are used as functions off the pair diagonal. The $g_i$ are genuine $L^2$ maps into the free labeled space. Indeed on their support $|y_i|\asymp|c_i|$, and the same annulus estimates as for (3) hold with $k=1$, including a dilation. The sum is permutation invariant with the graded action. Reversing the order of the two inner labels acts trivially on the even singlet wave including its orbital part. Choose the small support ratio of $\zeta$ so that the three supports of $\chi_i$ are pairwise disjoint except at the origin. Use full Euclidean measure on the labeled space and its invariant subspace. In this convention the sum in (6) is isometric on functions supported on the three disjoint permuted copies when starting with one pair-symmetric copy. This explains the square root. Equivalently use quotient measure for the all-singleton lift and multiply an invariant labeled amplitude by $\sqrt{3!}$. The internal pair lift then uses its own $\sqrt{2!}$, giving the same conversion.

## 4. Matching the two descriptions of the same separated tube

Let $J_3$ be the scalar-center all-singleton identification of the [infrared resolution](BFSS-Infrared-Resolution.md#1-statement-and-interpretation), in full labeled norm, and let $(\mathcal U_k h)(C)=k^9 h(kC)$ in the eighteen-dimensional Jacobi plane. Then
$$
\left\|\left(k^{-9/2} Z_{\rm edge}\Gamma_k^*
                    -J_3\mathcal U_k\mathcal G\right)P_{\ge2}\right\|
                         \longrightarrow0 .
\tag{7}
$$
A constant common phase can equivalently be included in $a$, by choosing the same ordering of fast sections in the two descriptions. It has no effect on the pairings below.

Here are details of this norm comparison.

* Restrict to a compact scaled annulus as in Section 2. On the derivative support the internal radius is also comparable to $1/k$. In (4) replace $\Phi$ by the two-body lift of $\tau$. By the shell error in the tail law this costs $O_\delta(k^{3/2})$ after the overall scaling, since the internal norm error on those shells is $O_\delta(k^6)$ compared to the bound $O_\delta(k^{9/2})$. The derivative of the cutoff costs $O_\delta(k)$, and the free center extension on this annulus has norm $O_\delta(k^{-1})$ by (3) of the on-shell proof. Thus it suffices to match products of fast ground sections.
* In the internal two-color tube the diagonal relative vector is $y_i$, and the internal normal has size $O_\delta(\sqrt k)$ in each fixed scaled moment. The functions of $Y/R$ in $L$, the cutoff derivative divided by $k$, and the section frames can therefore be evaluated on the internal commuting tuple at an error tending to zero in norm. For $[q_{v_0},\zeta]$ the radial symbol there is the Clifford matrix in the internal diagonal color with label $\gamma(\widehat y_i)v_0$, times the radial derivative and $-i$. This is exactly the $y_i$ symbol in (6). The $c_i$ symbol is unchanged. In particular neither term changes the internal fast line at leading order.
* On these commuting profiles the internal pair and the two external pairs are all separated by fixed positive scaled distances. The two external planes in the old slice use normal vectors perpendicular to the difference of the two **block** centers. In the all-singleton slice each uses its actual pair difference. To describe the change precisely, multiply the matrix tuple by $k$. Fast displacements are then $k^{3/2}$ times bounded variables on bounded normal sets. At zero displacement the center and flag maps agree, combining the outer flag and the internal flag in the nested description. To first order a change of flag adds a commutator with the diagonal tuple. On the normal of each external pair this is exactly a longitudinal vector along that pair's actual difference, so the new normal is the orthogonal projection onto the actual perpendicular plane. This map from the old perpendicular plane is invertible uniformly since the two directions have dot product bounded away from zero. The internal normal is already perpendicular, and the diagonal variations are unchanged. The slice maps and inverses are smooth on the compact separated sets by [the differential and injectivity calculation](BFSS-Unequal-Separations.md#2-a-uniform-perpendicular-slice). Hence on bounded fast sets the scaled centers differ by $O_\delta(k^3)$, the scaled fast variables differ from their linear transforms by $O_\delta(k^{3/2})$, and the gauge rotation beyond the fixed flag identification tends to identity. The corresponding derivatives in the fast change and its Jacobian converge as well.
* The two unitary density changes supply the positive square root of the absolute Jacobian of this linear transverse change. This follows by the chain rule for the same ambient measure, or by the slice comparison in [OpenAI §4.2 and the change of slices on p. 31](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). The common orbit measure factors through the nested compact flags by invariant integration. The commuting calculation of [the exact external section](BFSS-Unequal-Separations.md#6-compression-on-the-internally-commuting-locus) gives the actual product oscillator in the oblique planes. Under the displayed projection it is the normalized positive Gaussian in the new planes. The spin ground vectors use the actual differences in both descriptions. The parallel phase of OpenAI §4.2 is compatible with permutations. Equivalently the ratios of the spin sections have zero derivative on the separated configurations, and comparison with the pair directions equal to the block direction fixes the external phase by positive overlap. Products of the fast lines are even. Thus the same constant phase works for all labelings and the slow factors transform by the ordinary graded color changes in (6).
* The transformed envelope becomes $\Gamma_1^* f$ in the scaled center. Its derivatives on compact sets are uniformly bounded on the unit angular ball by Fourier integration. The same is true of the tail profile on a compact set of nonzero scaled pair distances. Domination on bounded normal sets, followed by the uniform oscillator tail bounds, proves the norm comparison there, uniformly on the angular ball. There are finitely many local direction charts on this scaled support. The factors are $k^{7/2}$ from the energy extension, $k^9$ from the homogeneous tail, $k$ from the derivative, and $k^{-9/2}$ from the prefactor in (7), giving the unitary factor $k^9$ of $\mathcal U_k$. The norm conversion is precisely that after (6). Remove the annular truncation by the two uniform tails. This proves (7).

## 5. The free resolvent in the pairing

The maps $J_3\mathcal U_k\mathcal G P_{\ge2}$ are uniformly bounded into the physical dilation graph. The section derivative and cutoff bounds proving this are the ones in [the weighted comparison](BFSS-Threshold-Boundary.md#5-weighted-boundary-values), and center dilation commutes with $\mathcal U_k$. For fixed nonreal spectral argument, the unweighted resolvent pairing of these maps for $Q/k$ tends to the corresponding pairing of $\mathcal G$ for $B_0$. Indeed the comparison off the axis in [the inverse identity](BFSS-Threshold-Boundary.md#6-comparison-on-the-continuous-spectrum) has a power error. We spell out why the two inner identification factors give identity here.

The image of the angular unit ball by $\mathcal G P_{\ge2}$ is relatively compact in the free space: truncate at the two ends as in Section 2, and the remaining integral kernel from the compact sphere is square integrable. The same is true after a fixed free nonreal resolvent. For a fixed free vector in the all-singleton channel approximate by smooth functions supported on compact separated position sets away from zero. On these sets the all-singleton lift is asymptotically isometric under $\mathcal U_k$ by the Gaussian normalization and cutoff decay. For the adjoint of the $1+2$ comparison on such a lifted wave, its tube either misses that support or the internal radius is $\gtrsim 1/k$. In fact the distance to tuples with at most two joint eigenvalues is bounded below by a positive constant in the scaled support. In a $1+2$ tube this requires $|Y|+|z|\gtrsim1/k$, and the corresponding product of the internal zero state and the scalar fast line has vanishing tail uniformly on this region. The exact size-three zero projection vanishes in norm on such inputs by its spatial tail. These statements follow by fiber Cauchy–Schwarz and apply after discarding the arbitrarily small Gaussian tails of the input lift. Boundedness and compactness of the image therefore give
$$
J^* J_3\mathcal U_k\mathcal G
       =\iota_3\mathcal U_k\mathcal G+o_{\rm op}(1)
\tag{8}
$$
on $P_{\ge2}$, where $\iota_3$ inserts the all-singleton component. The free charge conjugates under $\mathcal U_k$ to $k B_0$. Apply uniform boundary continuity as in Section 2 to (7)–(8). Only norm convergence at fixed nonreal argument and uniform graph bounds on the original sources are needed.

Since $d$ maps degrees at least three to degrees at least two, we have proved
$$
\boxed{\displaystyle
P_{\ge3}\mathcal L_{Q/k}(G_k)P_{\ge3}
   =k^9 P_{\ge3}\mathcal L_{B_0}(\mathcal G)P_{\ge3}
                                         +o_{\rm op}(k^9).}
\tag{9}
$$
In (1) on this compression $\mathcal G$ is evaluated only on degrees at least two. In contrast, the full sphere bound on $\mathcal L_{Q/k}(G_k)$ is $O(k^7)$ by (3), and on $P_{\ge2}$ it is $O(k^9(1+|\log k|))$. These last estimates will be useful at orders strictly below nine.

## 6. Separating the direct terms

We give the direct term in a form suitable for computing angular traces. Use (14) of [the paired lift estimate](BFSS-Three-Color-Lift.md#proposition-2-residual-and-local-pairing-estimates). Denote by $F^{(m)}$ the pairing of two extensions $\Gamma_1^*$ at momentum length one with the uncut biform of total weight $m$ in that expansion. Explicitly, with derivative indices contracted, its integrals have integrands
$$
\big(p_c^{d'}\Gamma_1^* f(c)\big)^*
       R^{d+d'-m} B_{m,d',d}(c/R)
                   \,p_c^d\Gamma_1^* g(c).
$$
In this formula use the derivative convention of the coefficients, absorbing constant factors of $i$ into them if necessary. Define also the direct edge pairing on a single labeled copy by
$$
\langle f,F^{\rm edge}g\rangle
           =\langle\chi_i U_i f,g_i g\rangle .
\tag{10}
$$
The second argument means application of the source map $g_i$ of (6). The derivatives of the cutoff keep this integral off the internal diagonal except at the origin, and it is independent of $i$.

On the compression to degrees at least three the direct term is
$$
k\{d,F_k\}=\sum_{m=6}^{10} k^{m-1}\{d,F^{(m)}\}
                   +k^9\{d,F^{\rm edge}\}+o_{\rm op}(k^9).
\tag{11}
$$
Here and in using (11) the harmonic projections are applied **outside** the anticommutator. On degrees at least two the expansion through $m=9$ has error $o(k^8)$. On the whole sphere the expansion through $m=6$ has error $o(k^5)$.

For the estimates, write $l_1,l_2$ for the available Taylor vanishing orders of the two waves, using one degree less on a side multiplied by $d$, bounded below by zero. On $1\lesssim R\le1/k$ a term of total weight $m$ in $kF_k$ costs per shell at most
$$
C k^{8+l_1+l_2} R^{9+l_1+l_2-m}.
\tag{12}
$$
On $R\ge1/k$ it costs $C k^{m-1}(kR)^{1+d+d'-m}$ by the annular spherical estimate, where $d,d'$ in this exponent are derivative counts. For $m=6$ the left lift is the leading section, so there are at most three derivatives total. At $m\ge7$ through ten there are at most four. The exponent is strictly negative in every case, including the error of weight $10+1/2$ with up to five derivatives. The compact radial cutoff contributes $O(k^{8+l_1+l_2})$. Thus on the indicated compressions the terms retained can be extended through zero and scaled by the change of variables $c\mapsto kc$, giving the powers in (11). The edge correction (17) of the lift paper has size $O(R^{-10})$. Its limit on compact scaled annuli is (10) by the same replacement as in Section 4 and the radial symbol there, or directly by the internal tail probability. Its two tails have the stated bounds at $m=10$. This proves (11) and both weaker statements. $\square$

The only use of the unknown local coefficients $B_{m,d',d}$ below will be their weights and order bounds. The universal, unlabeled propagation term in (9) retains the overlap of different choices of pair through the free resolvent.
