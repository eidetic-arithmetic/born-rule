# Which gauge-invariant details survive half a physical period?

**Jason Gray and Nick Etz**
OpenAI Codex assisted with proofs and synthesis. Three Luna readers searched the historical sources. Checked against `ecf6b152b`.

The old scale theory asks what an observer loses by reducing resolution. Yang–Mills asks how much a distant observer can still predict. **Keep the distant observer at full resolution. Refine only the source, and measure the change in its prediction of the distant slice.** This gives a positive sum with no error amplification. The rate of that sum on the running Wilson family remains open.

## A one-sided resolution identity

Use the [periodic Wilson setup](Wilson-bridge-gap.md#2-why-the-experiment-controls-all-transfer-eigenvalues) with $M\ge 2$, $d=\lfloor M/2\rfloor$, physical period $L=Ma$, Perron-normalized transfer $T$, $Z_M=\operatorname{Tr}T^M$. Let $q(x,z)=K_d(x,z)K_{M-d}(x,z)/Z_M$ be the density of opposite spatial slices, $p$ the common marginal density and $S$ the integral operator with kernel $\sqrt q$.

All densities can be taken on **gauge orbits** relative to pushforward link Haar measure. Indeed the integrated time links make the kernel invariant under separate vertex gauge transformations at the two ends. If $U$ is pullback from the quotient, it is an isometry and $S=U S_{\rm orb}U^*$ by integration against the conditional Haar laws. This preserves every nonzero singular value. It needs neither a gauge section nor a free action.

For a source orbit $x$ form the unit vector
$$
 F(x)(z)=\sqrt{q(x,z)/p(x)}\quad\text{in }L^2(dz).
$$
Take increasing source readouts $\mathcal A_0\subset\mathcal A_1\subset\cdots$ from the trivial field to the Borel field modulo $p$. Finite nested metric partitions suffice on the compact metrizable quotient. Set $F_j=E_p[F\mid\mathcal A_j]$ and $B_j=E_p\|F_j-F_{j-1}\|^2$ for $j\ge1$. Average the square roots **before** taking a squared norm.

**Proposition.** With $X,X'$ independent draws from $p$,
$$
 \sum_{j\ge1}B_j
 =E[1-\operatorname{aff}(q(\cdot\mid X),q(\cdot\mid X'))]
 =1-\|S^*\sqrt p\|^2=:B,\qquad
 1-Z_M^{-1/2}\le B.
$$
For even $M=2d$ the full singular spectrum is $\sigma_i(S)=\lambda_i(T)^d/\sqrt{Z_M}$ and
$$
 1-Z_M^{-1}\le B\le 1-Z_M^{-2}.
$$

**Proof.** Orthogonal differences in $L^2(p\,dx;L^2(dz))$ sum in squared norm to $1-\|E_pF\|^2$ by density of the increasing readouts. Expanding the square with an independent copy gives the affinity identity. Direct integration gives $E_pF=S^*\sqrt p$. Apply [equation (7)](Wilson-bridge-gap.md#4-opposite-slices-and-a-sufficient-estimate-on-one-physical-cube) to bound its squared norm by $Z_M^{-1/2}$. At even period the two arcs coincide in length and $K_d$ is pointwise positive, so $S=T^d/\sqrt{Z_M}$. This proves the spectrum and the stronger lower bound. For the upper bound take the positive unit Perron vector $v$. Then
$$
 Z_M p(x)=\int K_d(x,z)^2\,dz\ge |(T^dv)(x)|^2=v(x)^2.
$$
Thus $\langle v,\sqrt p\rangle\ge Z_M^{-1/2}$ and $\|S^*\sqrt p\|^2\ge Z_M^{-2}$, as required.

**How to measure a tail directly.** Given a common readout at level $J$, draw two conditionally independent source orbits from its equilibrium fiber. Average their distant-law affinity deficit over that experiment. The answer is exactly $\sum_{j>J}B_j$, by the same conditional variance proof. In particular a whole unresolved ultraviolet tail costs one comparison. No Markov assumption on the blocked fields enters. The law at the distant end integrates over both arcs of the torus.

## A physical experiment and its failure modes

Choose a physical length $r$ independent of $a$. On nested spatial grids at lengths $r,r/2,\ldots$ read the gauge orbit of the coarse links obtained by ordered products along subdivided edges. Include wrapping edges. Use nested integer subdivisions down to single links, retaining earlier records. Products transform at their endpoints, so these are measurable readouts on fine orbits for any compact matrix group. Thin path products might lose their physical content in the limit. The identity also permits other invariant block data appended at each level.

Start with just two tests. For the first physical grid $\mathcal A_1$ bound

1. $B_1$, the variance across coarse records of the mean prediction vector.
2. $E[1-\operatorname{aff}(q(\cdot\mid X),q(\cdot\mid X'))\mid\text{shared record}]$ averaged by first drawing the record **once** with its ordinary probability and then sampling its fiber twice. This is $B-B_1$. Conditioning two initially independent records on equality would give wrong cell weights and can be undefined.

Require each bound to be $\exp[-(\mu-o(1))L]$ after taking mesh limsup at fixed $L$, then growing $L$ along the chosen volumes. Since $Z_M\le(1-B)^{-2}$, the [separated insertion proof](Wilson-bridge-gap.md#3-removing-the-periodic-time-boundary-with-separated-fields) then gives a physical gap at least $\mu$ under its continuum hypotheses. At even period this test is equivalent in exponential rate to small $Z_M-1$. No change of parity in the construction is assumed. Failure could be due to a phase label, in which case the [one-component test](Wilson-bridge-gap.md#7-an-exact-test-for-one-component-when-the-mixture-fails) is weaker.

**First missing estimate.** Bound the shared-record experiment uniformly in the number of refinements. A sufficient alternative is $B_j\le C e^{-\mu L}w_j$ for positive summable weights independent of mesh. If $B>C e^{-\mu L}$ and the weights sum to one, some $j$ violates that inequality. This index may diverge. For example let the source consist of $n$ fair independent bits and transmit its last bit through a fixed noisy binary channel with crossover $\epsilon\in(0,1/2)$. Read bits in order. Every fixed early term vanishes eventually, while $B_n=(1-2\sqrt{\epsilon(1-\epsilon)})/2$. This is an abstract obstruction to exchanging limits. A finite-resolution test of ordinary coarse independence can miss even more, since averaging laws and averaging their square roots are different operations.

## What the older programs actually supply

The [early physics chronology](../../../ops/repo-map-2026-12/dossiers/O.md#L7-L59), [December 8 tower record](../../../ops/repo-map-2026-12/dossiers/V.md#L217), [incident recovery](../../../ops/repo-map-2026-12/dossiers/incident-recovery.md#L174-L182) and [revised thread essay](../../../ops/repo-map-2026-12/dossiers/research-threads.md#L4639-L4664) lead to different parts of the argument.

* **Which information survives blocking?** [Dynamical Adelic Renormalization, loss and equality](../../relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/flagships/physics-adelic-rg/dynamical-adelic-renormalization/Dynamical-Adelic-Renormalization.tex#L986-L1013) identifies the decrement for a fixed finite candidate experiment with expected posterior KL divergence. The deterministic tail is the intersection of the readout fields. Its [compact convolution theorem](../../relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/flagships/physics-adelic-rg/dynamical-adelic-renormalization/Dynamical-Adelic-Renormalization.tex#L94-L105) kills individual Fourier modes transverse to a support-difference subgroup and retains quotient phases. Independent increments and abelian multiplication do essential work there. Even weak convergence to Haar can coexist with total variation distance one.
* **When does a cut preserve all the information needed here?** [Paper A, data processing and Markov-cut isometry](../../relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/foundations/wall4-2d-critical-tower/PaperA-Hellinger-Spectral-Markov-Bottlenecks.tex#L224-L253) gives the finite square-root kernel argument. Coarsening increases the top singular value. A good coarse value therefore gives no upper bound on the fine defect. Conditional product fibers give exact isometry, as for the gauge quotient above.
* **Can we discard the hidden variables?** [Blocking to Memory, reversible collapse](../../relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/path-space-transfer-and-uniform-memory/blocking-to-memory-bridge/Blocking-to-Memory-Bridge.tex#L173-L216) identifies a two-step return defect with conditional variance. Vanishing gives lumpability under reversible positive equilibrium. [Paper B, delayed returns](../../relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/foundations/wall4-2d-critical-tower/PaperB-Epstein-Zeta-Wavelet-RG-and-Thermodynamic-Ising-Ghosts.tex#L250-L280) explains the danger without reversibility. Here we take the variance of the entire distant prediction, avoiding iteration of a guessed coarse transition.
* **Why can individually contracting scales fail together?** The [multiscale forgetting tower](../../relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/foundations/wall4-multiscale-tower/Wall4-MultiScale-Forgetting-Tower.tex#L261-L304) gives a reversible double tree with thin-shell norm $1-q_0$ for inward probability $q_0$, yet combined hidden radius tending exponentially to one for outward/inward ratio $b>1$. Its truncation estimate weights old errors by powers of $b$. Those are coordinate eliminations. Orthogonal differences of conditional predictions avoid that amplification in the accounting, without proving smallness.
* **Can memory escape to fine scales?** [Recovery synthesis](../../RECOVERY-SYNTHESIS.md#what-survives-a-change-of-scale) separates coupling, law and environment. [All scales](../../scale-recovery/all-scales.tex#L68-L124) requires arbitrarily fine observed cells on the relevant support for its linear squared-increment recovery problem. [Intrinsic renormalization](../../intrinsic-eidetic-renormalization/Renormalization.md#L68) requires observational equivalence to survive allowed continuations. Here the continuation is the entire opposite orbit. The [revised Ising cut results](../../../ops/repo-map-2026-12/dossiers/research-threads.md#L4640-L4650) separate two scalar magnetizations from the full adjacent cut. A lower bound for adjacent cuts does not preclude loss over a long arc.
* **What already decays exponentially?** [Information through arbitrary islands](../../relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/flagships/physics-adelic-rg/dynamical-adelic-renormalization/Dynamical-Adelic-Renormalization.tex#L1601-L1616) proves a conditional information bound in a finite-alphabet reduction with a second height moment and restricted couplings. Given the entire visible record, disconnected hidden components reconstruct independently. A long connecting component is rare. The [finite-core calculation](../../relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/flagships/physics-adelic-rg/dynamic-seam-unit-heights-and-brauer-histories/finite-cores-and-escaping-information/sections/chain.tex#L81-L173) also keeps synchronized configurations explicitly. The [gauge chapter](../../relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/flagships/physics-adelic-rg/monograph-parts/p5-gauge.tex#L7) controls a plaquette quantity, insufficient for distant slice independence.

### A precise transfer from the island argument

For a source record $A$ at level $J$ one has
$$
 \sum_{j>J} B_j\le I(X;Z\mid A).
$$
Indeed conditional expectation minimizes squared prediction error. Use $\sqrt{q(z\mid A)}$ as a competitor. Its error is the expectation of twice the affinity deficit, bounded by expected relative entropy by Jensen and $1-u\le-\log u$.

Suppose an auxiliary record $V$ allows reconstruction by disconnected components. For any event $E$ measurable in $(A,V)$ such that $X,Z$ are conditionally independent given $(A,V)$ off $E$, put $k(A,V)=D_{\rm KL}(P_{XZ\mid A,V}\Vert P_{X\mid A,V}\otimes P_{Z\mid A,V})$. Then
$$
 \sum_{j>J} B_j\le I(X;V\mid A)+
 \Pr(E)^{1/2}\|k\|_2.
$$
This is the chain rule after adjoining $V$ to the distant observation, followed by Cauchy–Schwarz. It explicitly charges for revealing the visible record. Even $X=Z=V$ a fair bit and $A$ trivial gives zero conditional dependence given $V$ but $B=1/2$.

**Next construction.** Seek a coupling of two Wilson slabs with a shared source record that makes their distant orbits agree unless a connected disagreement crosses a physical buffer. The expected failure probability bounds the tail directly since affinity deficit is at most total variation. This bypasses both the information cost of revealing a whole bulk record and the second moment of $k$. The missing ingredients are a gauge-compatible coupling, a uniform crossing estimate after summing over possible starts, and a separate coarse variance estimate. A small per-link failure probability with a prefactor growing like $(L/a)^3$ does not suffice.

**A sharper version needs no moment bound.** In fact
$$
 \sum_{j>J} B_j\le I(X;V\mid A)+2\Pr(E).
$$
At each $A$ compare the joint law of $(X,V,Z)$ with the law drawing $X$ independently of $(V,Z)$ given $A$ and preserving both marginals. Squared root distance (twice affinity deficit) after dropping $V$ bounds the tail on averaging, by the same competitor argument. Dropping $V$ decreases that distance by Cauchy–Schwarz. Before dropping it, disintegration over the common $V$ marginal gives the average squared root distance between $P_{XZ\mid A,V}$ and $P_{X\mid A}\otimes P_{Z\mid A,V}$. On $E$ this is at most two. Elsewhere the common $Z$ factor cancels and the remaining squared root distance is bounded by $D_{\rm KL}(P_{X\mid A,V}\Vert P_{X\mid A})$. Integration proves the claim. Thus a rare connecting event suffices if the auxiliary record reveals exponentially little extra source information.

## Which part of B follows from the December 28 genealogy?

Checked on `e34ae8a0c`. The [December 2 arrow](../../eidetic-synthetic-cohomology-comparison/RENORMALIZATION-LINEAGE.md#the-correction-before-the-move) preserves attainable thresholds. Duplicating one microscopic minimizer changes its thermal weight without changing any minimum. The [common history theorem](../../eidetic-synthetic-cohomology-comparison/INVENTION.md#L277-L289) requires a common continuity modulus even after insertions. It controls short times. The [older two-leg estimate](../../relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/flagships/physics-adelic-rg/path-space-collar-arithmetic-rg/Path-Space-Collar-Arithmetic-RG.tex#L99-L130) concerns coarse past versus coarse future given a coarse present under finite-state mixing. For independent fair bits $U_n$, the Markov state $(U_n,U_{n+1})$ has independent visible outputs $U_n$, yet the fine present predicts the next output exactly. Thus zero visible memory alone does not settle B.

The reusable proof is [intrinsic renormalization, Theorem 10](../../intrinsic-eidetic-renormalization/Renormalization.md#L278-L301). Replace worst-case linear accuracy by mean squared prediction error and explicitly charge the use of a prescribed record. Its confining Schrödinger estimates do not enter.

### Optimal linear compression versus a physical record

For any orbit readout $A$ let $D(A)=E\|F-E[F\mid A]\|^2$. Take a real singular expansion $S=\sum_i s_i u_i\otimes v_i$ in decreasing order, starting at zero, omitting zeros. Set $g_i=u_i/\sqrt p$ and $w_i=s_i^2$. Then
$$
 D(A)=\sum_i w_i E\operatorname{Var}(g_i\mid A),\qquad
 \sum_i w_i=1.
$$
Indeed the coordinates of $F(x)$ in the right basis are $s_i g_i(x)$. Use Parseval after conditional centering. The $g_i$ are orthonormal in the source probability space. In particular the sum for $i<r$ is precisely the price of failing to predict the first $r$ coordinates. The rest is bounded by $\delta_r=\sum_{i\ge r}w_i$.

**Two-sided capacity test.** Every record with at most $r$ values satisfies $D(A)\ge\delta_r$. Conversely for $0<\eta<1$ there exists a gauge-invariant record with at most $(1+2/\eta)^r$ values and $D(A)\le\delta_r+\eta^2$.

For the lower bound the reconstruction takes values in a subspace of dimension at most $r$. Orthogonal projection onto it captures at most $\sum_{i<r}w_i$, since the capture fractions $\|P v_i\|^2$ lie in $[0,1]$ and sum to at most $r$. For the upper bound the first $r$ coordinates lie in the Euclidean unit ball pointwise. A maximal $\eta$-separated net covers it and disjoint balls of radius $\eta/2$ give the count. Encode the nearest center with deterministic tie breaking and reconstruct it with all further coordinates zero. Conditional expectation only improves that error. This construction can depend on the whole torus. A continuous grid record has no finite alphabet bound unless quantized.

### An estimate without an assumed first gap

At even period write $E_i=-a^{-1}\log\lambda_i(T)$. Then $w_i=e^{-LE_i}/Z_M$. For an integer $2\le k<M$ and threshold $H>0$,
$$
 D(A)\le
 \sum_{E_i<H} w_i E\operatorname{Var}(g_i\mid A)
 + e^{-(L-ka)H}\frac{Z_k}{Z_M}.
$$
Factor each high-energy weight into its $k$-step part and the remaining exponential. Both traces use the **same spatial box, coupling and mesh**. No new continuum convergence at period $ka$ is used. For instance with $k=M/2$, a mesh-uniform ratio $\le e^{(c+o(1))L}$ makes the high part decay at rate at least $H/2-c$. This input is open. The estimate works even with many slow modes. It does not estimate their number or their measurability on a local grid.

**Next test.** For a candidate physical grid $A$, estimate the low sum by approximating each normalized mode $g_i$ by a grid function in $L^2(p)$, retaining its weight. Include the Perron mode since $p$ need not equal the ground-state density. Separately bound the shorter trace ratio. This would settle B if both bounds decay exponentially. Even exact recovery of all slow coordinates leaves their variance across coarse records (C) untouched.

## A Wilson disagreement experiment with one connectivity record

[Spatial Flow SF6](../continuation-selected-renormalization/Spatial-flow.md#L213-L242) truncates a probability chain rule for a planned sequence of Potts restrictions with $4(T-1)/(T+1)<1$. Its error is in pinned single-site log odds. [Cluster Flow CF1](../continuation-selected-renormalization/Cluster-flow.md#L9-L30) retains boundary connectivity under gluing. Here is a direct transfer to compact Wilson links. It bounds the **joint** law of all distant links and allows averaging over equilibrium source pairs. No Potts representation of a group character is needed.

**Exchange construction.** On a finite torus fix two source assignments $x,y$ on the first spatial slice. Draw independent Wilson completions $U,V$ at those pins. Use any exact product factorization over product reference measure with positive factors $f_b$ on finite coordinate sets $b$. For a plaquette the coordinates are its four links. At fixed pairs define
$$
 W_b=f_b(U_b) f_b(V_b),\qquad
 m_b=\min_{J\subseteq b} f_b((U^J)_b) f_b((V^J)_b)
$$
where the superscript exchanges the two copies on $J$. Independently given the completions open factor $b$ with probability $1-m_b/W_b$. Join all its coordinates if open. Delete identical pinned coordinates from each join. Let $C$ be the event that some differing source coordinate connects to any target coordinate. Then
$$
 1-\operatorname{aff}(q(\cdot\mid x),q(\cdot\mid y))
 \le \operatorname{TV}(q(\cdot\mid x),q(\cdot\mid y))
 \le \Pr(C\mid x,y).
$$

**Proof.** For fixed open flags the unnormalized joint density is a product of $m_b$ for closed and $W_b-m_b$ for open factors. Exchange both copies on every component disjoint from differing pins, treating isolated free coordinates as singleton components. The product reference measure is preserved. Closed factors are invariant under every subset exchange. Open factors undergo a full exchange or none, with equal pins immaterial. This involution preserves the conditional joint law with flags. Couple the first target before exchange to the second target after exchange. They coincide off $C$. Projecting to gauge orbits only decreases TV. The construction uses a common frame under simultaneous gauge changes, and the bound holds for every choice of source representatives because the orbit targets are independent of that choice.

Draw a common $A$ once, then conditionally independent source orbits. Averaging gives $D(A)\le\Pr(C)$. For trivial $A$ this bounds the entire $B$, including coarse information. In either experiment a single draw of flags suffices for every subsequent graph restriction that retains the terminals and joins remaining coordinates connected through retired ones. This follows by splitting paths at retained vertices. Changing the conditioning experiment can require a new draw.

**Using a common coarse gauge record.** For an embedded subdivided grid with disjoint edge interiors, equal coarse orbits permit frames agreeing on all its fine source links. First align coarse products at the grid vertices. Along each subdivided edge successively choose internal vertex gauges to match all but the last link. Equality of products then forces the last link. Thus those coordinates disappear from the disagreement graph exactly. One may use measurable choices by compactness and measurable selection on the finite products of compact metric groups. This does not make the grid a separating surface.

**A quantitative regime.** For $f_b=\exp(\beta\,\mathrm{Re\,Tr}(U_b^{\rm hol})/N)$ in an $N$-dimensional unitary representation with $\beta\ge0$, each opening probability is at most $p_0=1-e^{-4\beta}$. In four dimensions each link meets six plaquettes and has at most 18 choices of next plaquette and exit link together. A shortest crossing uses distinct plaquettes and at least $\lfloor M/2\rfloor$ steps. Conditional independence of the flags and a union bound give, for $18p_0<1$,
$$
 \Pr(C)\le 3M^3\frac{(18p_0)^{\lfloor M/2\rfloor}}{1-18p_0}.
$$
This is a strong-coupling check. The [older heat-bath comparisons](Purity-and-Confinement.tex#L859-L866) also operate at small influence. The displayed bound becomes useless as $\beta$ grows.

### A physical version that permits rare bad cells

Keep both terminal slices. Divide the other coordinates into retained interface variables and private interiors such that no original factor meets two interiors. Integrate each interior with all factors touching it, obtaining a positive function of its boundary. Keep interface-only factors, assigning each once. Fubini proves exactness for both pinned laws. Group retained variables into disjoint packets, keeping source, target and free variables separate. Apply the exchange proof to these new factors, taking minima over **packet** swaps. This operation resamples no microscopic field in the integration step. Its connectivity law can differ from that of the microscopic flags.

For a checkable sufficient estimate suppose there are at most $C_0(1+L/r)^3$ source packets, at most $D$ choices of next factor and exit packet, and crossing length at least $cL/r$ at fixed physical $r$. For every simple candidate path $\gamma$ of length $n$ require
$$
 E\prod_{b\in\gamma}(1-m_b/W_b)\le u^n,\qquad Du<1,
$$
where the expectation uses the actual source-pair experiment and its independent completions. The preceding path sum then gives $D(A)\le C_0(1+L/r)^3(Du)^{\lceil cL/r\rceil}/(1-Du)$. This permits large individual openings. A one-cell average cannot replace a path product because the bulk fields correlate the flags. For instance a single shared Bernoulli variable copied to all opening probabilities gives the same positive crossing chance at every length.

**The open transfer.** Test the path product on integrated physical interfaces, including factors confined to their seams. Neighboring packets can still share ultraviolet fluctuations along a whole face. Simply grouping raw links does not show $Du<1$. For B the common source grid can improve the experiment. For C one must also handle different records or select a phase. SF6's [dilute phase experiment](../continuation-selected-renormalization/Spatial-flow.md#L242-L268) illustrates that distinction.

### Checks on the other proposed transfers

* [SF1–3](../continuation-selected-renormalization/Spatial-flow.md#L21-L162) optimizes visible interaction order in a planar Potts experiment. Four-dimensional plaquette interfaces have a different incidence geometry. [Failed Laws](../../tensor-galois/failed-laws/Failed-Laws.tex#L775-L802) derives a Wilson cost from weakly coupled probes. Its small probe parameter is not a running Gibbs coupling.
* [Gauge compactness](../sections/plaquette-compact.tex#L8-L44) needs bounded nonconcentrating plaquette energy and eventual bundle triviality for its strong frames. [Logarithmic curvature](../sections/logenergy.tex#L58-L100) tests ultraviolet tails of fermion minors in controlled frames. Neither gives a probability estimate for the exchange factors.
* [Reversible local sampling](../sections/local-mixing.tex#L113-L160) removes absolute batch size but retains the weight ratio and local acceptance constants. [Spectral transfer](../spectral-transfer/README.md#L14) estimates group walks. Neither controls joint spatial-interface weights. The [clock calculation](../sections/physical-scale.tex#L253-L303) is why the path count above is in fixed physical units.
