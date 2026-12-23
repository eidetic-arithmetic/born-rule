# The cluster threshold in each rotation sector of finite BFSS matrices

The [two-body criterion](BFSS-Open-Channels.md) has a qualitative change at larger matrix size. A cluster can itself carry a positive-energy normalizable state. The first continuum in a prescribed rotation sector can then begin above zero. Here we determine its threshold for every finite $N$ in terms of smaller systems.

## 1. Operator and channels

Use precisely the trace-orthonormal, undeformed relative operator $H_N$ on the gauge-invariant Hilbert space $\mathcal H_N$ of [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), (1.1)–(1.2). We use Proposition 2.1 and Lemma 2.3 there for the charge square and domain, and Lemma 4.3 and **A compatible phase** in §4.2 for the neutral fast ground line. In particular, on the physical form domain and for any fixed real unit spinor $v$,
$$
\mathfrak q_N[\Psi]=\|Q_v\Psi\|^2,\qquad
H_N=-\tfrac12\Delta+V_N+B_N,\qquad
V_N=\tfrac12\sum_{i<j}|[X_i,X_j]|^2,\qquad
\|B_N(X)\|\le C_N|X|.
$$
Here the bracket uses the real compact color algebra convention of that paper. The supercharge is linear in first derivatives and quadratic in $X$. Rotations $G=\operatorname{Spin}(9)$ preserve the form. Let $\lambda$ denote a full physical rotation type, and set $H_1=0$ on $\mathbb C$ of even parity.

For an unordered proper partition $\pi=(n_1,\ldots,n_k)$ of $N$, $k\ge2$, let
$$
Z_\pi=\{(c_1,\ldots,c_k)\in(\mathbb R^9)^k:\sum n_i c_i=0\},
\qquad |c|^2=\sum n_i|c_i|^2 .
$$
Let $\mathcal S_\pi$ be the Clifford module of the $16(k-1)$ real center fermions. On the slow Hilbert space use
$$
\begin{split}
\mathcal H_\pi&=\left[L^2(Z_\pi;\mathcal S_\pi)
 \ \widehat\otimes\ \widehat{\bigotimes}_{j=1}^k\mathcal H_{n_j}\right]^{\mathfrak P_\pi},\\
H_\pi&=-\tfrac12\Delta_{Z_\pi}+\sum_j H_{n_j}.
\end{split}
\tag{1}
$$
The hats use the graded tensor convention for Clifford generators. The group $\mathfrak P_\pi$ permutes equal-sized blocks with the action inherited on the block-diagonal Clifford module: ordinary exterior action in the polarization $\gamma^1\gamma^2\gamma^3$, including the graded exchange of internal factors. No extra scalar sign is introduced by a fast ground line. The same space results by imposing the full block gauge action and the permutations on the block-diagonal operator. Denote the bottom of $H_\pi$ in type $\lambda$ by $\nu_{\pi,\lambda}$, with value $+\infty$ for an empty space, and put
$$
\nu_{N,\lambda}=\min_{\pi\ {\rm proper}} \nu_{\pi,\lambda}.
$$

### Theorem 1. Rotation-resolved essential spectrum

For each finite $N\ge2$ and every physical rotation type,
$$
\boxed{\qquad \sigma_{\rm ess}(H_N|_\lambda)=[\nu_{N,\lambda},\infty) .\qquad}
\tag{2}
$$
The interval is empty when the threshold is infinite. The lower bound also holds on any direct sum of types, using the infimum of their thresholds. Equivalently the threshold is the infimum of **sums of point energies** of proper subblocks, allowing zero, when the corresponding center and internal states carry the specified type with the exchange rule (1). We prove this last formulation in Section 6. The essential spectrum result is independent of any scattering-completeness hypothesis at the smaller sizes. The [threshold table](BFSS-Zero-Channels.md#theorem-1-threshold-table) evaluates the zero boundary explicitly.

The issue in the lower bound is the exact threshold. Freezing an oscillator naively at separated centers can leave errors of order one or larger when internal blocks grow with the separation. We use a nearby exact neutral fast kernel of a single supercharge, as in the threshold paper. A second issue is the rotation type. The charge depends on $v$ and the fast projection at noncommuting blocks need not preserve the type. We use two projections, one for the graph estimate and one for equivariance.

## 2. An intrinsic neighborhood of a commuting stratum

In this proof $R$ denotes a large shell scale with $R\le|X|\le 2R$ (a different fixed annulus works as well). Near a fixed nonzero commuting matrix tuple the distinct joint eigenvalue vectors define blocks of sizes $\pi$. On the **scaled** shell choose a compact patch of such scalar centers, with all separations bounded below by $\delta>0$. Include its rotations and equal-size relabelings. Write $c$ also for the tuple of scalar matrices on these blocks. Use physical size for the following coordinates, so the separation is at least $\delta R$. Let $\mathfrak k_0$ be the block diagonal trace-zero subalgebra and $\mathfrak n$ its orthogonal complement. Take
$$
b=c+Y,\qquad Y\in\bigoplus_j\mathfrak{su}(n_j)^9,\qquad
X=\operatorname{Ad}(g)(b+z),\qquad
z\in\mathcal N_c=\{z\in\mathfrak n^9:\sum_i[c_i,z_i]=0\}.
\tag{3}
$$
In the last condition $i$ indexes the nine spatial components of the tuple $c$, rather than the blocks. Equivalently $z$ is orthogonal to $([w,c_i])_i$ for every off-block $w$. In particular the real dimension of $\mathcal N_c$ is $8\dim\mathfrak n$. Require $|Y|+|z|\le\epsilon R$, where $\epsilon$ is sufficiently small for the patch. All bundle statements use the block gauge group and equal-block permutations.

Here are coordinate details. The stratum of conjugates of these separated scalar centers is a smooth submanifold locally parametrized by the centers and the color flag, modulo block permutations. Indeed a generic spatial linear combination separates the blocks, and its spectral projections give smooth local frames. The tangent directions are center displacements and $([w,c_i])_i$. Their Euclidean normal space consists exactly of $(Y,z)$ in (3). Thus (3) is the normal bundle map. On a compact inner patch it is one-to-one modulo the specified actions for small $\epsilon$, by the tubular neighborhood theorem, applying it on a slightly larger patch. Equivalently the local inverse function theorem and compactness give a common radius, since two limiting descriptions at zero normal displacement agree modulo block gauge and permutations. This choice of **perpendicular** fiber, in place of choosing one fixed spatial separating axis, makes the tube equivariant under every rotation.

The orbit Jacobian and estimates below can be obtained directly. Use orthonormal frames for $\mathcal N_c$ transported from the scaled patch. Its frame derivatives in $b$ are $O(1/R)$, and it is independent of $Y$. Scale infinitesimal off-block gauge displacement by $1/R$. At $z=0$ the differential has the diagonal slow block $db$ and the off-block map
$$
(w,dz)\longmapsto ([w,b_i/R])_i+dz .
\tag{4}
$$
At $Y=0$ the two images are orthogonal and the first has smallest singular value at least $\delta$ in the off-block directions, up to a fixed metric constant. Thus (4) is uniformly invertible in the patch. At nonzero $z$ the additional columns from the frame, flag and commutators with $z$ cost $O(|z|/R)$ in the scaled differential. The inverse has the same error by uniform invertibility. In particular the density relative to orbit volume, $db$ and normal Lebesgue measure is
$$
R^{\dim\mathfrak n} j(b/R,z/R)
$$
with a smooth strictly positive local $j$ bounded above and below and with all fixed derivatives bounded on the smaller patch. All invariant integrals use the quotient measure, or equivalently labeled centers with division by $|\mathfrak P_\pi|$. The fixed orbit constant is taken into the unitary density change. The flat pullback includes the positive density square root and, on setting $t=\sqrt R\,z$, the change of normal Lebesgue measure. Throughout this proof $t$ is a transverse coordinate, not physical time.

### 2.1 Raw local bounds

Consider invariant unit inputs supported in a tube patch, with bounded form energy as $R\to\infty$. Use a compact smooth core first. The Hamiltonian formula bounds the physical derivative and the commutator multiplier norms by $C\sqrt R$. The off-block part of $[X_i,X_j]$ has leading term $[c_i,z_j]+[z_i,c_j]$ of norm at least $c_\delta R|z|$ in the collection of pairs. Indeed on each pair of blocks it is exterior multiplication by the center difference on a vector perpendicular to that difference. The errors are bounded by $C(|Y|+|z|)|z|$. Shrink $\epsilon$ to absorb them. The coordinate estimates, including the density change, give for the pulled-back wave $\psi$
$$
\|p_b\psi\|\le C\sqrt R,\qquad
\|p_t\psi\|+\|t\psi\|\le C .
\tag{5}
$$
Here $p=-i\partial$ in the indicated frames. All fixed frames can be taken on finitely many charts. Where a local estimate is used on the entire patch, use a smooth partition in the scaled centers with derivatives $O(1/R)$ and bounded overlap. No rotation projection will be made on those separate coordinate pieces.

### 2.2 The charge expansion

In the flat density pullback the charge has the form
$$
Q_v=\sqrt R\,E_v(b/R)+Q^\pi_v+\mathcal R_v .
\tag{6}
$$
Here $Q^\pi_v$ is the slow block charge acting on $b$ at fixed transverse coordinates in each frame. It includes **all** internal commutators. $E_v$ acts only on the fast modes, with the usual slow Clifford grading sign. It is odd in the fast fermions and linear in $(p_t,t)$. Its coefficients are smooth on the compact scaled neighborhood. The remainder is a finite sum of uniformly bounded smooth coefficient matrices multiplying terms of types
$$
 R^{-1},\qquad R^{-1}|t|^2,\qquad
 R^{-1}t_j p_{t_k},\qquad R^{-3/2}t_j p_{b_k}.
\tag{7}
$$
The bounds include one $t$ derivative of the coefficients. We give the derivation since the chart differs from Lemma 4.2 in the threshold paper.

In the kinetic symbol at $z=0$ use (4). The slow derivatives have precisely their original coefficients. For the off-block derivatives use the transpose inverse of (4) on the normal derivative and the orbit derivative. The former gives $\sqrt R$ times a fast Clifford matrix times $p_t$, and the latter has size $O(1/R)$ because the physical function on the flag is fixed by gauge covariance and the orbit coordinate was scaled by $1/R$. At $z\ne0$ the inverse differential differs by smooth coefficients times $z_j/R$. Acting on the fast and slow derivatives these give the last two types in (7). Logarithmic derivatives of the density in physical length have size $O(1/R)$. The bracket decomposes into $[b,b]$, the linear part $[b,z]+[z,b]$ in the off-block colors, and $[z,z]$. These give respectively the slow multiplier, $\sqrt R$ times the linear fast multiplier, and the second type in (7). Frame changes differentiate a rotation of $t$, which gives another $O(1/R)t_j p_{t_k}$ term. This proves (6)–(7).

## 3. The two fast projections

On the invariant slice the fast variables and fermions are neutral under the block central torus. At $Y=0$, $E_v(c/R)$ is precisely the neutral perpendicular oscillator charge of [OpenAI, Lemma 4.3, §4.2](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). Its normalized kernel section $\chi_0(c/R)$ is an even Gaussian times the spin ground line, independent of $v$, and has the ordinary block and permutation transport. It is equivariant for all of $G$. Indeed the pair spin line over each oriented direction is transported by $G$ from a vector fixed by $\operatorname{Spin}(8)$, and the permutation phase is the one computed there. Products introduce no signs for these even lines.

For small $|Y|/R$ we use a unit fast section $\chi_v(b/R)$ of the **exact kernel of $E_v(b/R)$**, with projection $P_v$. It is even, equivariant for block gauge and permutations, and
$$
\|\chi_v-\chi_0\|\le C_\delta |Y|/R,\qquad
\|\partial_b\chi_v\|\le C_\delta/R
\tag{8}
$$
in a fixed frame. These estimates hold with the fixed oscillator moments through order two as well. To check the extension of the neutral-line argument to (4), the center operator has uniform gap on its fast orthogonal complement, and its graph norm is equivalent to the first oscillator norm by the neutral oscillator square. The perturbation in the perpendicular chart is linear in $(t,p_t)$ with coefficients $O_\delta(|Y|/R)$. The same resolvent Neumann series on a small circle about zero used in Lemma 4.3 therefore applies. In the oscillator spaces with norms $\|(1+N_{\rm osc})^{k/2}\cdot\|$ for any needed finite list of integers $k$, the center resolvent gains one order and the linear perturbation loses one by the creation and annihilation identities. The rank-one projection remains even and the eigenvalue is zero by oddness. Normalize the projection of $\chi_0$ onto this line to fix the section. This proves (8) and a uniform positive fast gap in absolute value after decreasing the neighborhood. The argument treats the fast operator alone, with the slow Clifford space as multiplicity. We do not claim that the perturbed line is independent of $v$.

### 3.1 Concentration

For any bounded-energy unit sequence in the tube,
$$
\|(1-P_v)\psi\|\longrightarrow0 .
\tag{9}
$$
Use a smooth even cutoff $\zeta_M(t)$ to $|t|\le2M$, equal to one through $M$. By (5) the deleted mass in norm is $O(1/M)$. The commutator of the full charge with this cutoff divided by $\sqrt R$ costs $C/M+o(1)$, and the remainder (7) on the cut wave divided by $\sqrt R$ tends to zero for fixed $M$. Hence
$$
\limsup_{R\to\infty}\|(E_v+R^{-1/2}Q^\pi_v)\zeta_M\psi\|\le C/M .
$$
In the squared norm the slow Clifford multipliers anticommute with the fast operator. The only anticommutator is from differentiating its coefficients, of size $O(1/R)$ times a linear oscillator operator. Its expectation is bounded by $C/R$ on the fixed cutoff using (5). Drop the nonnegative slow square and use the neutral gap. Then remove the cutoff and send $M\to\infty$. On multiple frames apply this argument with a partition in squares on the base. The quantities in (9) are intrinsic.

### 3.2 The sharp projected bound

Define $\eta_v=\langle\chi_v,\psi\rangle_{\rm fast}$ and $\eta_0=\langle\chi_0,\psi\rangle_{\rm fast}$, extended by zero on the rest of the slow space. Equivariance puts both in the physical slow space of (1). Only $\eta_0$ need inherit the exact rotation type of the input. We have
$$
\|Q^\pi_v\eta_v\|\le\|Q_v\Psi\|+O(1/R),\qquad
\|\eta_0-\eta_v\|\le C_\delta\epsilon,\qquad
\|\eta_v\|\to1 .
\tag{10}
$$
For the first bound project (6) onto $\chi_v$. Its fast term vanishes. Differentiating the bra in the slow term costs $O(1/R)$ by (8). In (7) the oscillator moments transfer to the bra; integrate the $p_t$ derivative by parts also on the smooth coefficients. The final type in (7) costs $C R^{-3/2}\|p_b\psi\|\le C/R$. These are bounds on the difference of the slow charge and the projected full charge, so the leading norm constant is exactly one. Overlaps of frames add only the already estimated connection terms. The second inequality follows from (8) and the third from (9). This completes the local estimates.

## 4. The exterior lower bound

Let $\Lambda$ be any set of rotation types and $\nu=\inf_{\lambda\in\Lambda,\pi}\nu_{\pi,\lambda}$. We prove that for unit tests in their isotypic sum supported outside balls tending to infinity the energy liminf is at least $\nu$.

For any prescribed $\tau>0$ choose around **each** commuting point of the unit sphere a rotation- and gauge-invariant neighborhood as above, small enough that $C_\delta\epsilon<\tau$ in (10). The separation and admissible internal radius can depend on the point. These neighborhoods are open also at repeated centers because all internal displacements are allowed in a small ball. Compactness gives a finite subcover of the commuting locus. Supplement it by a region separated from that locus, where $V_N\ge c |X|^4$. Use a smooth invariant partition in squares on the sphere and a dyadic radial partition in squares with supports on fixed-ratio annuli. Such partitions follow by averaging subordinate cutoffs over the compact symmetries, then normalizing. Their total squared gradient is $O_\tau(|X|^{-2})$ at infinity. The kinetic localization identity loses at most that multiple of the mass.

It suffices to prove the asserted bound with a factor $(1-\tau)^2$ for each finite lower threshold below or equal to $\nu$. Indeed a violating sequence after localization would have a normalized piece with no larger limiting energy, up to the vanishing localization cost. Pass to one of the finite angular patches along a subsequence; the shell scale tends to infinity. The noncommuting region is impossible by the quartic bound. In a tube patch use (10). The invariant cutoffs preserve the isotypic sum, so the slow pair satisfies
$$
\|\mathbf1_\Lambda \eta_v\|\ \ge\ \|\eta_v\|-\|\eta_v-\eta_0\|
\ \ge\ 1-\tau-o(1).
$$
Here $\mathbf1_\Lambda$ is the slow isotypic projection. The slow square $H_\pi$ preserves these types. Thus for any finite $0\le b\le\nu$,
$$
\mathfrak q_N[\Psi]+o(1)\ \ge\ \|Q^\pi_v\eta_v\|^2
=\mathfrak q_\pi[\eta_v]\ \ge\ b\|\mathbf1_\Lambda\eta_v\|^2.
$$
Now take $\tau\downarrow0$, and arbitrarily large $b$ if $\nu=+\infty$. Core tests suffice by compact group projection, form approximation and radial cutoff. The same argument works on shells of any fixed bounded ratio by a finite rescaling of the patches.

This gives the lower bound for essential spectrum: on a weakly null unit sequence of bounded form energy the mass on every bounded ball tends to zero. Indeed localize by a radial cutoff; the complementary form is nonnegative, and on the ball the matrix potential is bounded, giving local $H^1$ compactness. Apply a second partition in squares at a large fixed radius, discard the nonnegative interior form, and let the radius tend to infinity. This also proves compact resolvent on the indicated sum if the lower bound is infinite. No uniform estimates as $N$ increases are asserted.

## 5. Lifting a slow spectral packet

In (1) separate the center radius $r=|c|$ and its angular sphere. The infimum $\nu_{\pi,\lambda}$ equals the infimum of
$$
H_{\rm int}=\sum_j H_{n_j}
$$
on the exchange-invariant angular space
$$
\left[L^2(S(Z_\pi);\mathcal S_\pi)
\ \widehat\otimes\ \widehat{\bigotimes}_j\mathcal H_{n_j}\right]^{\mathfrak P_\pi}_\lambda .
\tag{11}
$$
One inequality discards the nonnegative center kinetic form. For the other use smooth angular functions and radial shells tending to infinity with kinetic cost tending to zero. The diagonal coincidence sets on the sphere have measure zero, so the angular tests may vanish in neighborhoods of them. The cutoffs can preserve all symmetries.

We detail a core fact used here. Compact smooth invariant tests form an **operator** core for the internal sum. In the full Euclidean space the smooth matrix Schrödinger expression has negative part bounded by $C(1+|Y|)$. A deficiency vector is locally smooth by elliptic regularity. Testing against a squared cutoff through radius $L$ and taking the real part bounds its cutoff gradient in norm by $C(1+L)^{1/2}$ times its full norm. The imaginary part then bounds the cutoff mass by $C(1+L)^{1/2}/L$ times its full squared norm, forcing zero as $L\to\infty$. The same proof applies after compact group projection, or one can average the full core. The self-adjoint closure on the invariant subspace agrees with the given form operator since they agree on tests. On (11), finite sums of smooth angular functions times compact smooth internal tests are consequently a graph core after projection by rotations and permutations; internal energy commutes with those projections. Removing angular coincidences costs nothing in the internal graph norm.

Choose a partition with $\nu_{\pi,\lambda}<\infty$ and write $\nu_0$ for this number. For a target $E\ge\nu_0$ fix $\kappa=\sqrt{2(E-\nu_0)}$. Given $\varepsilon>0$ take a smooth unit vector $f$ from the preceding core in (11) with $\|(H_{\rm int}-\nu_0)f\|\le\varepsilon$. Let $d=\dim Z_\pi$ and
$$
F_R(c,Y)=r^{-(d-1)/2} R^{-1/2}\eta(r/R)e^{i\kappa r} f(c/r,Y),
\quad \eta\in C_c^\infty(1,2),\quad\|\eta\|_2=1 .
$$
Then $\|F_R\|=1$ and
$$
\|(H_\pi-E) F_R\|\le\varepsilon+O_f(R^{-1}).
\tag{12}
$$
The radial derivatives through every fixed order are bounded in norm, as are the internal derivatives, for this fixed test. Angular kinetic terms cost $O_f(R^{-2})$.

Use (3) on its compact separated angular support. In flat slice density lift by the normalized center fast line $\chi_0(c/R)$, cut off smoothly where $|z|$ reaches a small fixed multiple of $R$, and return by the inverse unitary coordinate transformation. Call this map $J_R$. It is equivariant under gauge, permutations and all rotations, with $J_R^* J_R$ tending to identity on the tests used here. The construction is global over this support by the intrinsic normal bundle, the ordinary permutation law of the fast section and the positive density factor. A union of the compact separated center patches with the same block sizes has a common tube radius after decreasing it. The tests have bounded internal support, so fit inside for large $R$. Smooth cutoff errors in the oscillator variable are smaller than every inverse power by its Gaussian decay. We can use a normalized cut line to have exact isometry on that support.

For both $F=F_R$ and $F=Q_v^\pi F_R$, the expansion (6) gives
$$
\|Q_v J_R F-J_R Q^\pi_v F\|=O_f(R^{-1/2}).
\tag{13}
$$
In fact $E_v(c/R)\chi_0=0$ and $E_v(b/R)-E_v(c/R)$ has coefficients $O_f(1/R)$ on this internal support. There is a factor $\sqrt R$ in (6). Slow derivatives of the fast line cost $O_f(1/R)$. All terms of (7) have norm $O_f(1/R)$ by Gaussian moments and the stated derivative bounds. This calculation works in the full physical space prior to fixing a rotation label on the charge output.

Set $\Psi_R=J_R F_R$. Pair (13) with $Q_v\Phi$ and integrate the charge by parts once on the term $J_R Q^\pi_v F_R$. The second instance of (13) and (12) yield
$$
|\mathfrak q_N(\Phi,\Psi_R)-E\langle\Phi,\Psi_R\rangle|
 \le(\varepsilon+O_f(R^{-1/2}))\|\Phi\|_{\rm form}.
$$
Here $\|\Phi\|_{\rm form}^2=\mathfrak q_N[\Phi]+\|\Phi\|^2$. This avoids applying a large fast charge to a norm-small error. Choose $\varepsilon\downarrow0$ and then shell radii tending sufficiently rapidly to infinity. The unit sequence is weakly null from its support and has type $\lambda$. The form version of Weyl's criterion follows directly from the spectral theorem: the residual square measures the spectral integral of $(x-E)^2/(1+x)$, bounded below away from any neighborhood of $E$. No finite-rank spectral neighborhood can contain the limiting mass of a weakly null sequence. Thus $E\in\sigma_{\rm ess}(H_N|_\lambda)$. This proves (2).

## 6. Reducing the threshold to normalizable subclusters

For each partition replace the internal factors in (11) by point eigenspaces, taking the direct sum over the permutation orbit of the chosen tuple of energies **before** imposing exchange invariance. Keep the sum of those energies if the resulting angular space contains $\lambda$. Let $b_{N,\lambda}$ be the infimum of all such sums, with empty infimum $+\infty$. We prove
$$
\nu_{N,\lambda}=b_{N,\lambda}.
\tag{14}
$$
The inequality $\nu_{N,\lambda}\le b_{N,\lambda}$ follows directly from (11). We give details of the reverse, including the role of equal blocks.

**An exchange observation.** For $k\ge3$ the set of rotation types in (11) is unchanged by imposing the permutation symmetry, provided the internal subspace is stable under the permutations, as for an energy orbit. Indeed almost every labeled center configuration has all its pairwise distances distinct. The exceptional equalities are proper polynomial conditions, also on the weighted center sphere, since one may first translate any generic configuration to weighted mean zero and then rescale. A nonidentity permutation of at least three labels moves an edge of the complete graph. Partition the generic configurations into finitely many regions by the strict ordering of all edge lengths. These are rotation invariant, and each region is disjoint from its nontrivial permutation images. A nonzero vector of type $\lambda$ has nonzero restriction to one of them, still of that type. Averaging this restriction over the permutation group cannot annihilate it by disjoint supports. The same proof allows starting with one ordered tuple of internal eigenspaces and finishing in its exchange orbit. For two equal blocks this observation need not hold, which is why their actual exchange rule remains in (14).

**Induction.** The claim is immediate for $N=2$. Suppose it holds at smaller sizes. Take a nonzero spectral piece below energy $E$ of the internal sum on (11) in type $\lambda$. If it has any all-point component, the orthogonal decomposition into permutation orbits of joint eigenspaces supplies an eligible sum below $E$. Otherwise, forgetting exchange temporarily, decompose into the pure point and continuous parts of each subblock and its rotation types. These projections commute with the diagonal rotations and the internal energies. Choose a nonzero ordered component with at least one continuous factor; for point factors also fix their eigenvalues. For each continuous factor of size $n_j$ and type $\mu_j$ the energy is bounded below by its essential threshold $\nu_{n_j,\mu_j}$ by (2). The sum of these lower bounds and the point energies is strictly less than $E$ because of the nonzero spectral piece in $[0,E)$.

Replace each such continuous factor by a proper channel of point subclusters carrying its type with total energy arbitrarily close to that lower bound, using induction. This is a statement of representation occurrence: one copy of the specified type suffices in each replacement, since after forgetting exchange the tensor product contains $\lambda$. Center angular functions can equally be taken on the full Euclidean center space by inserting any radial profile. The refined center space is the **orthogonal direct sum** of the old center space and all new relative center spaces by the weighted mean decomposition. Its Clifford module is their graded tensor product. Thus the resulting ordered refined channel still contains $\lambda$, with total point energy below $E$. It has at least three blocks. The exchange observation now imposes the new permutations without losing the type. This proves $b_{N,\lambda}\le\nu_{N,\lambda}$ by taking $E$ down to the infimum. It covers also the case where a lower endpoint of a continuous part belongs to the point spectrum. Theorem 1 follows. $\square$

The formula uses the actual energies of smaller normalizable clusters, including the positive point spectrum proved for SU(2) by [OpenAI](https://github.com/openai/math/blob/main/preprints/Positive-eigenvalues-of-the-relative-SU-2-BFSS-Hamiltonian-October-5-2026/positive-eigenvalues-relative-su2-bfss.pdf). It is a description of spectral sets and lower thresholds. In particular it makes no assertion that the many-cluster wave operators exhaust the continuous subspace for $N>2$.

[Finite checks](checks/check_bfss_cluster.py) test the normal projection, center Jacobian scaling, the transverse coercivity identity and the weighted refinement of center spaces.
