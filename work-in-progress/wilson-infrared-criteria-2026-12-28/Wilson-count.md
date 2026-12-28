# A bounded state count on one transition interval forces a gap

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the argument and review. We use the [thermal transition measure](Wilson-physical.md#4-test-the-energy-transferred-by-a-word) with exactly its buffered words, normalizations, continuum limits and reconstructed Poincaré components. This result needs no concentration of source energies near zero. The quantitative counting bound remains open.

## 1. Count the destination states once per source bin

Fix $0<u<v<\infty$. On each actual regulator partition the nonnegative finite energy axis into countably many nonempty bounded intervals $B$ with disjoint membership, possibly depending on the regulator. Write $b_B=\inf B$, $P_B$ for its spectral projection, $d(I)$ for the number of energy eigenvectors in $I$ counting multiplicity, and $Q_B$ for the projection on $B+[u,v]$. Omit bins without source states. With $\lambda_i=e^{-aE_i}$, $L=Ma$, $Z=\sum_i\lambda_i^M$ in Perron units, put
$$
 R=\frac1Z\sum_B e^{-Lb_B} d(B+[u,v]).
$$

**Theorem.** If $R$ stays bounded on a common sequence realizing the prescribed iterated limits, there is no spectrum in $(0,v)$ in any supported component. A common bound on compatible mesh subsequences at increasing chosen volumes suffices. The same conclusion holds if bins covering only part of the spectrum are used, provided the omitted rows have vanishing normalized thermal probability. In particular under the [thermal concentration premise](Wilson-physical.md#4-test-the-energy-transferred-by-a-word) it suffices that $d([u,v+\epsilon])/Z$ stay bounded for one $\epsilon>0$, using the single bin $[0,\epsilon]$.

**Finite estimate.** Let $A_j$, $1\le j\le N$, be buffered word kernels with common slab width $s$ in steps, $D=T^{M-2s}$, and
$$
 S_B=Z^{-1}\sum_j A_j^*DP_B A_j,\qquad
 W=\sum_B\operatorname{Tr}(Q_B S_B).
$$
Every transition in $[u,v]$ from a retained row is included in $W$ with its full weight from (6) of the thermal test. There may be extra transitions. For any integer $0<r<M-4s$,
$$
 W^2\le R\sum_{j,k}
 \frac{\operatorname{Tr}(T^{M-4s-r} A_j A_k^* T^r A_k A_j^*)}{Z}.       \tag{1}
$$

Indeed weighted Hilbert–Schmidt Cauchy–Schwarz bounds $W^2$ by $R\sum_B Z e^{Lb_B}\operatorname{Tr}(S_B^2)$. Expand the square in the source eigenbasis. For $i,\ell$ both in $B$,
$$
 e^{Lb_B}\lambda_i^{M-2s}\lambda_\ell^{M-2s}
 \le\lambda_i^{M-4s-r}\lambda_\ell^r .
$$
The two exponents removed are $2s+r$ and $M-2s-r$, summing to $M$. The coefficients multiplying these weights are $|(A_j A_k^*)_{i\ell}|^2$. Dropping the same-bin restriction gives (1), with no factor increasing with $r$. Finite truncations followed by monotone convergence suffice. The omitted-row assertion follows from the four-word Cauchy–Schwarz bound in [Corollary 4](Wilson-physical.md#4-test-the-energy-transferred-by-a-word), with the omitted projection in place of the upper tail.

## 2. Why bounded rank suffices

Suppose the mixed heat spectral measure for one buffered word $F$ has positive energy mass in $(u,v)$. We can take $F$ to be a spatial translation difference. Indeed averaging the squared difference over expanding spatial cubes retains twice the mass away from zero momentum. In each component there are no positive-energy states at one fixed momentum. Choose a boost axis perpendicular to the fixed spatial momentum. The boosted fibers have $p_\parallel=E\tanh\eta$ for rapidity $\eta$ and positive energy $E$. Distinct rapidities give disjoint sets with unitarily equivalent projections, impossible for nonzero projections in the separable cyclic reconstruction. The spectral condition puts all zero-energy states at zero momentum. Thus some finite translation difference still has positive weight in the interval and kills the vacuum in every component.

Take $F_j$ to be $N$ spatial translates of this difference. For any fixed choices, the weak convergence of thermal transition measures against a continuous filter supported strictly inside the interval gives $\liminf W\ge Nc$ for some $c>0$ independent of the translates and $N$. Use a filter between zero and one and the same physical heat time for each placement. Shifts of the lattice tests are rounded as in the separated trace proof.

Take the mesh and volume limits in (1) for fixed physical $ar\to t>0$. Each summand is a four-word expectation with positive buffers, including at the two adjoining pairs. Now let $t\to\infty$. Apply the separated two-word formula to the composite slab $A_j A_k^*$ of width $2s$ and its reflected adjoint. The mixed ground projection between the two whole pairs, as in the [joint character moment formula](Wilson-bridge-gap.md#7-an-exact-test-for-one-component-when-the-mixture-fails), gives
$$
 N^2 c^2\le (\sup R)\sum_{j,k}\int |\langle F_j,F_k\rangle_\xi|^2\,d\nu(\xi).
$$
Here the adjacent pair $A_j A_k^*$ has vacuum expectation equal to the reflected inner product up to ordering of conjugation. Its partner is its adjoint. No product of separately averaged expectations is used.

Average the translations independently over a spatial cube and increase its size, after all the preceding limits. For $j\ne k$ in a fixed component the average is the integral against two copies of the spatial spectral measure of $F$ of the squared normalized cube Fourier transform at the momentum difference. This tends to zero by dominated convergence since the measure has no atoms. The component norms are bounded by continuity on the compact character space. Only $O(N)$ diagonal terms survive. Letting $N$ increase contradicts $c>0$.

It follows by totality and continuity of the filtered component forms that every supported component has zero spectral projection in $(u,v)$. Finally any joint spectral point with energy in $(0,v)$ can be moved by a continuous family of boosts to energy in $(u,v)$, since energy grows without bound in a suitable direction. Joint spectral support is Lorentz invariant. This proves the theorem.

**What failure requires.** If a supported component has positive spectrum below $v$, then even the best such weighted counts must escape every fixed bound along the limiting sequence. A single growing multiplicity can do that. This is a necessary growth result, with no claimed rate. A massless theory with many spatial momenta is consistent with it. The theorem permits an arbitrary zero-energy mixture and does not select an ultraviolet character outside the specified construction.

## 3. A bound from the recent RG pin experiment

Use [Promises §8, Theorem 13 and Corollary 14](../../intrinsic-eidetic-renormalization/Promises.md#wilson) at the auxiliary even time $N=2\lceil M/2\rceil$ on the **same** spatial box and coupling. This choice handles odd actual periods. Write $F_x$ for the unit conditional root, $H(x,y)=\langle F_x,F_y\rangle$ for (14) there and $p$ for the auxiliary slice marginal. Keep the real kernel readings before thresholding. For a list $Y$ of $k$ pins put
$$
 D_Y=\mathbb E_{x\sim p}\,[1-H(x,Y)H(Y,Y)^\dagger H(Y,x)] .
$$
The dagger is the Moore–Penrose inverse. This is the loss from projecting onto the linear span of the pinned roots. Computing it needs no transfer eigenvectors. It is a different cost from the number of binary answers.

**Proposition.** Let $\delta_r$ be the tail beyond the largest $r$ eigenvalues of $T^N/Z_N$. For $k\ge r\ge1$,
$$
 \delta_k\le\inf_{|Y|=k} D_Y\le\frac{k+1}{k+1-r}\delta_r .
$$
Thus $2r$ pins suffice with a factor below two at any accuracy, even exponentially small accuracy.

**Proof.** The second moment of $F$ is $T^N/Z_N$ by gluing. The lower bound is the variational principle. Weight $k$ independent draws from $p$ by the determinant of their Gram matrix. Its integral is $k! e_k$ with $e_k$ the elementary symmetric sum of the second-moment eigenvalues. Indeed expand the Gram determinant in squared coordinate minors and integrate the independent rows using orthogonality. Finite projections increase to the full Gram determinant and the sums are nonnegative. Appending a further pin multiplies that determinant by the squared projection residual, including zero determinant cases. Thus the expected loss under this sampling is $(k+1)e_{k+1}/e_k$. Each $(k+1)$-subset contains at least $k+1-r$ tail indices. Marking one gives $(k+1-r)e_{k+1}\le\delta_r e_k$. If $e_k=0$ the support spans fewer than $k$ dimensions almost surely and one can capture it exactly.

**Uniform count estimate.** Choose bins $[jh,(j+1)h)$ for fixed $h>0$, and any $E_*>0$. Retain only source rows with energy at most $E_*$, intersecting the bins with that range. Put $C_h=3+\lceil(v-u)/h\rceil$. Then
$$
 R\le C_h\left[\frac{k}{Z_M}
    +\exp\{L(v+h)+a(E_*+v)\}\,D_Y\right].                       \tag{2}
$$
Indeed each destination is counted at most $C_h$ times. The first $k$ cost at most the first term. For every other counted destination $E_j\le b_B+h+v$ and $E_j\le E_*+v$, so $e^{-Lb_B}\le e^{L(v+h)+a(E_*+v)}\lambda_j^N$. Use $Z_N\le Z_M$ and $\delta_k\le D_Y$.

**Exact removal of the odd-period cost.** Use the same Gram readings directly at $N=M$ for either parity. For odd $M$ replace the conditional roots in the proof by the abstract feature vectors
$$
 F_x=(\lambda_i^{M/2}\phi_i(x))_i/\sqrt{K_M(x,x)} .
$$
The [positive-semidefinite continuous kernel](Wilson-bridge-gap.md#2-why-the-experiment-controls-all-transfer-eigenvalues) has this Gram representation by Mercer, with real orthonormal eigenfunctions $\phi_i$. Its normalized diagonal gives the sampling density and its second moment is exactly the diagonal thermal matrix. The feature vectors need not be nonnegative. The actual readings use only integer-step kernels. The determinant proof is unchanged, so (2) holds with the $a(E_*+v)$ term deleted and no source truncation. Consequently $k=O(Z_M)$ and $D_Y\le C e^{-L(v+h)}$ suffice uniformly on a common sequence realizing the prescribed limits. For a decay rate $m$ take arbitrary $v<m$ and $0<h<m-v$ to exclude the whole open interval $(0,m)$.

Tightness in Corollary 14 alone has no exponential rate. For example take a Perron state and $\lceil L\rceil$ copies of an excitation at energy $e\in(u,v)$. The ordered weights are uniformly tight as $L$ grows, whereas even the bin containing the vacuum costs at least $\lceil L\rceil/Z_M$. This diagnoses the missing rate for that transfer. It does not assert a Wilson counterexample.
