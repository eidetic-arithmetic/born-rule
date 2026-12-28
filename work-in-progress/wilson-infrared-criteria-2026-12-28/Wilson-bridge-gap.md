# A mass-gap test using equilibrium Wilson bridges

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the derivation and proof review (Astra 6.3), proof development and Lean checks (Sol 6.2), and source searches (Luna 6). This note uses the [continuum construction and scope in the audit](Yang-Mills-audit.md). **The reduction below is proved. The required quantitative mixing of the running Wilson measures is open.**

**Shortest route.** For opposite spatial slices $X,Z$ of a periodic Wilson lattice, the transfer matrix $T$ normalized to top eigenvalue one satisfies
$$
  \log\operatorname{Tr}(T^M)\le 2 I(X;Z).
$$
Here $M$ is the time period in lattice steps. [Section 4](#4-opposite-slices-and-a-sufficient-estimate-on-one-physical-cube) proves this inequality. The [trace argument](#3-removing-the-periodic-time-boundary-with-separated-fields) transfers an exponential rate in physical side length to the reconstructed Hamiltonian. [Section 7](#7-an-exact-test-for-one-component-when-the-mixture-fails) avoids a potentially unjustified demand for decay in the entire mixture.

## 1. The test on two copies of one torus

Fix a compact matrix group with nonabelian simple real Lie algebra. Work on the isotropic periodic Wilson lattices of a chosen construction. Write $a$ for the spacing, $M$ for the number of time steps, $L=Ma$ for the physical side. Use $a\downarrow0$ first at fixed $L$, then $L\to\infty$ on a common subsequence. All constants may depend on the group. The following experiment uses raw spatial links on slices. No field normalization enters the experiment.

1. Draw two independent copies of the Wilson torus. Read their spatial link configurations $(x,z)$ and $(y,w)$ at the ends of an arc of $d=\lfloor M/2\rfloor$ steps. The other arc has $e=M-d$ steps.
2. For each arc, compare the **conditional laws of its middle slice** given its two ends, in the two copies. Use the same orientation from first end to second on both arcs by reversing the second arc. Write $h_d,h_e$ for their Hellinger affinities $\int\sqrt{pq}$ with Haar reference measure.
3. Form the nonnegative number
   $$D=1-\mathbb E[h_d^2 h_e^2].$$
   For even $M$ one may instead use $1-\mathbb E[h_d^2]$. A sufficient upper bound for the first version is twice the sum of the two expected total variation distances, with TV normalized to lie in $[0,1]$.

**Theorem 1.** Suppose that for some $\mu>0$, along the chosen volumes,

$$
  \limsup_{a\downarrow0}D \le \exp[-(\mu-o(1))L].
  \tag{1}
$$

Use the separated Wilson convergence, reflection-compatible insertions and component reconstruction specified in §3. Then the continuum Hamiltonian has no spectrum in $(0,\mu)$ in every component in the support. It suffices to have (1) on a further mesh subsequence at each volume on which the same fixed-volume correlations converge. With the nontrivial stress-trace law the positive spectral threshold is finite.

This test needs **equilibrium endpoints only**. It allows exceptional boundary conditions, does not refer to the unknown ground state, and makes no assumption on the coincidence limits of renormalized fields. It is sufficient, potentially stronger than needed for one physical sector. Section 4 gives a local sufficient condition. Sections 5–6 develop weaker forms of control, and §7 tests just one component.

## 2. Why the experiment controls all transfer eigenvalues

Let $T$ be the one-step Wilson operator divided by its largest eigenvalue. Split each spatial plaquette weight equally between adjacent steps and integrate temporal links with Haar measure. The operator is symmetric with strictly positive continuous kernel on a compact space. It is positive semidefinite. Indeed the temporal factor in temporal gauge is a product of convolutions by $\exp(c\,\mathrm{Re\,Tr}(g))$ with $c\ge0$, positive definite by the nonnegative power series in a character and its conjugate. Integration of time links is the commuting vertex gauge projection, and the spatial multipliers sandwich the resulting positive operator. This also proves positivity when the operator is extended by zero off the invariant space. Compactness and strict kernel positivity give a simple top eigenvalue 1 with normalized positive eigenvector $v$. Powers of order at least two are trace class.

Write $K_j$ for the kernel of $T^j$ and $Z_j=\operatorname{Tr}T^j$. All traces here use the Perron normalization, which cancels from conditional probabilities. Gluing the Wilson action gives endpoint density $K_d(x,z)K_e(x,z)/Z_M$. For $0<r<j$ the bridge midpoint density is

$$
 p^j_{xz}(b)=K_r(x,b)K_{j-r}(b,z)/K_j(x,z).
$$

Take $r=\lfloor j/2\rfloor$. Put $u_j=K_j(x,z)K_j(y,w)$ and $v_j=K_j(x,w)K_j(y,z)$. If $h'_j$ denotes the affinity with the two right endpoints exchanged, then

$$
 \sqrt{u_j}\,h_j=\sqrt{v_j}\,h'_j.
 \tag{2}
$$

Both sides integrate the square root of the same product of four kernels. In particular $u_j h_j^2\le \sqrt{u_jv_j}$ since $h_j,h'_j\le1$. This cancellation has two uses.

**Worst-case version.** If every such affinity is at least $c>0$, then $c^2 v_j\le u_j\le c^{-2}v_j$. Integrate in $y,w$ against $v(y)v(w)$. The result is $c^2 v(x)v(z)\le K_j(x,z)\le c^{-2}v(x)v(z)$. This obtains a density ratio from a comparison in total variation, even for arbitrarily rare endpoints.

**Equilibrium version.** The endpoint density of the pair is $u_du_e/Z_M^2$. Integrating the product bound above and using Cauchy–Schwarz after grouping $u_d v_e$ and $v_d u_e$ gives

$$
 1-D \le \frac{\int\sqrt{u_d v_e\,v_d u_e}}{Z_M^2}
 \le \frac{\operatorname{Tr}(T^dT^eT^dT^e)}{Z_M^2}
 =\frac{Z_{2M}}{Z_M^2}\le \frac1{Z_M}.
 \tag{3}
$$

For $d=e$ use $u_d^2 h_d^2=u_d v_d(h'_d)^2\le u_d v_d$ instead. The middle ratio is the purity of the normalized positive operator $T^M/Z_M$. Thus, writing $\lambda_1$ for the largest nonvacuum eigenvalue (zero if absent),

$$
 \lambda_1^M\le Z_M-1\le D/(1-D).
 \tag{4}
$$

In particular (1) bounds $-a^{-1}\log\lambda_1$ from below by $\mu-o(1)$ in the stated order of limits. If a mesh limsup in (1) is used, allow a factor two for sufficiently fine meshes at each volume. The **trace** estimate in (4) will also be needed. A bound on a single eigenvalue does not by itself control thermally populated states of large multiplicity.

## 3. Removing the periodic time boundary with separated fields

Here are the precise inputs to the continuum step.

* Use a common family of local gauge-invariant insertions with the star and signed-reflection rules, finite lattice footprints for each fixed label and convergence of all separated smooth compactly supported test moments, first at fixed volume, then on the chosen volume subsequence. For OpenAI's calibrated family see [reality, rotated and localO](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/main/YM/Source/Construction.lean#L64-L101) and [the Wilson and reconstruction statements](https://github.com/yang-mills-group/OpenAI-YM-20261028#the-public-challenge). The degree threshold is harmless for each finite list. For another regularization these are hypotheses, including convergence for reflected conjugates.
* The mixture is the integral of the component Schwinger functions. Each component has the positive-time OS representation, with physical forward time translations $e^{-tH_\xi}$, and the corresponding Wightman reconstruction. The separated word functions vary continuously with the character, and the character measure has full support. See [the construction, §§5–6](https://github.com/yang-mills-group/YM/blob/main/docs/assessment-1.pdf).

Take a finite linear combination $F$ of words smeared in strictly ordered positive times, with a fixed positive buffer at **both** ends of a slab of $s$ steps, $as\to b>0$. Center at the finite-torus expectation, subtracting a scalar times the empty word. Write $A$ for its insertion kernel across the slab (terminal argument first), in the same per-step normalization as $T$, oriented so that $A^*$ is the reflected conjugate slab. The empty word gives $T^s$. Finite kernels are bounded at each cutoff. We do not require bounds uniform in the cutoff on their operator norms.

For $k$ steps of separation and $l=M-2s-k$, the reflected correlation on the circle is

$$
 C(k)=Z_M^{-1}\operatorname{Tr}(A T^k A^* T^l)
     =Z_M^{-1}\sum_{i,j}\lambda_i^l\lambda_j^k |A_{ij}|^2,\qquad\lambda_0=1.
 \tag{5}
$$

Cut at the outside faces of the two slabs. The finite quantities

$$
 B_r^+=Z_M^{-1}\operatorname{Tr}((AA^*)^r T^{M-2rs}),\qquad
 B_r^-=Z_M^{-1}\operatorname{Tr}((A^*A)^r T^{M-2rs}),\qquad r=1,2
$$

are expectations of two or four copies of separated words in a **fixed physical region**, once $L>4b$ with room to spare. They have finite iterated limits. There is no pointwise square of a local field. For rounded shifts, all tests converge in the smooth test topology on a common compact subset of a separated chamber. At each fixed volume pointwise convergence of the moment distributions on that space gives equicontinuity by uniform boundedness. Thus the rounding is harmless. The same argument applies to the scalar centering terms by expanding first.

Let $R=Z_M-1$. The terms in (5) split as follows.

* Centering gives $\sum_i\lambda_i^{M-s} A_{ii}=0$. By Cauchy–Schwarz, $|A_{00}|^2/Z_M\le R B_1^+$.
* For $i=0,j>0$ the sum divided by $Z_M$ is at most $\lambda_1^k B_1^+$. The reverse case contributes at most $\lambda_1^l B_1^-$.
* For $i,j>0$ the sum is convex as a function of $k$ between $0$ and $M-2s$ by weighted AM–GM, so is bounded by the larger endpoint. At the first endpoint its numerator is at most
  $$
  \sum_{i>0}\lambda_i^{M-2s}(AA^*)_{ii}
  \le \sqrt{R}\,\sqrt{\operatorname{Tr}((AA^*)^2T^{M-4s})}.
  $$
  This uses $(B_{ii})^2\le(B^2)_{ii}$ for self-adjoint $B$ and Cauchy–Schwarz with factors $\lambda_i^{M/2}$ and $\lambda_i^{M/2-2s}$. At the other endpoint interchange $A$ and $A^*$. This proof uses only the trace at the **original period**.

Now $ak\to t\ge0$ fixed. The long-arc term vanishes, as do the double-excitation and vacuum errors. Since $B_1^+=C(0)$, (4) gives for the mixed continuum correlation centered with its own mean

$$
 0\le C_{\rm mix}(t)\le e^{-\mu t} C_{\rm mix}(0).
 \tag{6}
$$

At any $t$ this is an average of nonnegative spectral integrals, including the between-phase variance of the mean. For each fixed word sum $F$, any positive integrated mass on $[0,\mu-\epsilon]$ contradicts (6) as $t\to\infty$. To see the conclusion even on null characters, for any continuous nonnegative function supported below $\mu$ on $[0,\infty)$ approximate it uniformly by polynomials in $e^{-E}$ (extend at infinity by zero). The component norms are continuous and bounded on the compact character space. Thus these filtered quadratic forms are continuous in the character. A zero average forces them to vanish everywhere on the support. In particular the component means equal the mixed mean. The centered words span a dense subspace of the vacuum orthocomplement by OS construction, hence all its subthreshold projections vanish. This proves Theorem 1. The same argument on any smaller closed subinterval suffices if only rates below $\mu$ are available.

**Why the trace step matters.** In an abstract transfer take eigenvalues $1$ and $e^{-ma}$ with multiplicity $\lceil e^{mL}\rceil$ and the insertion distinguishing those two subspaces. The first excitation costs $m$, yet the centered thermal return stays of order one and is constant in time. This example concerns the inference from a regulated gap alone. It makes no claim about a Wilson action.

## 4. Opposite slices and a sufficient estimate on one physical cube

Let $q$ be the equilibrium joint density of opposite slices $X,Z$ in §1. Define $S:L^2(dz)\to L^2(dx)$ to have kernel $\sqrt{q(x,z)}$, a pointwise square root. The first integral in (3) divided by $Z_M^2$ is $\operatorname{Tr}((SS^*)^2)$. For any product density $r\otimes s$,

$$
 Z_M^{-1}\ge \operatorname{Tr}((SS^*)^2)
 \ge \|S\|_{\rm op}^4\ge
 \operatorname{aff}(q,r\otimes s)^4.
 \tag{7}
$$

Indeed test $S$ against $\sqrt r,\sqrt s$. Taking the product $Q$ of the actual marginals, Jensen gives $Z_M\le e^{2I_q(X;Z)}$, with information in nats. Also $Z_M\le(1-\operatorname{TV}(q,Q))^{-4}$.

**Corollary 2.** In (1) one may use $1-\operatorname{aff}(q,Q)$, $\operatorname{TV}(q,Q)$ or $I_q(X;Z)$ in place of $D$, since constant factors disappear in the rate. This test uses only two slices at **half** the physical period. It bypasses bridge sampling and the need for a worst-case estimate at exceptional boundary configurations.

### A block coupling

This route is in the tradition of the Dobrushin–Shlosman finite-size criteria. See also [Bhattacharjee, Bhattacharya, Lockwood and Romanov, version 7](https://hexagonmath.org/2610.00341v7). Their block variables, metrics and scale descent have their own hypotheses. Here we work directly with the periodic Wilson integrals.

Group the four outgoing links at each vertex and tile by cells of physical side lengths in $[b_0,2b_0]$ for fixed $b_0>0$. Round subdivisions by integer partitions. A plaquette meets only cells at mutual sup distance at most one. Consider a translate of $B=\{1,\dots,n\}^4$ in cell coordinates and its one-cell exterior shell. For two boundary assignments differing just at relative shell site $z$, let $c_z$ bound the minimum expected number of unequal cells in a coupling of the two conditional laws on $B$. Require common bounds over placements and allowed cell sizes. The hypothesis is

$$
 \sum_{z\in\partial B}c_z\le\alpha n^4,\qquad 0\le\alpha<1.
 \tag{8}
$$

Here $n,b_0,\alpha$ are fixed as the UV cutoff is removed and $L$ grows. One can choose different $c_z$ at different cutoffs with the same sum bound. The entire vector of links in a cell is one variable. Separate marginal comparisons with incompatible couplings do not prove (8).

**Proposition 3.** Under (8) the physical gap is at least $\kappa/(4b_0)$ whenever $e^{\kappa n}\alpha<1$ and $\kappa>0$.

**Proof.** Cut the full time circle at the first slice, conditioning on that slice. Compare arbitrary two such laws. Condition also on terminal strips of bounded cell width so the active cylinder consists of full layers. There are $O(m^3)$ spatial cells per layer for $m=1+L/b_0$.

Let $r_i$ be the cell depth from the nearer end and $w_i=e^{\kappa r_i}$. Choose a coupling minimizing $\sum_i w_i p_i$ where $p_i$ is the disagreement probability. Compactness and lower semicontinuity give a minimizer. For each translated block entirely inside, keep the coupled exteriors and resample the interiors optimally for the unweighted cost. The new marginals remain Gibbs laws. To avoid a measurable selection assumption, partition boundary spaces into finitely many sets of diameter below $\epsilon$, use optimizers at representatives, and glue maximal marginal corrections. At fixed mesh the conditional densities vary continuously in total variation, so the cost error tends uniformly to zero.

Changing one exterior cell at a time and using the triangle inequality for transportation cost, optimality gives

$$
 \sum_{i\in u+B}w_i p_i
 \le e^{\kappa n}\sum_{z\in\partial B} c_z w_{u+z}p_{u+z}.
$$

Extend boundary weights by one and disagreements by at most one. The weight comparison uses only time separation at most $n$ cells. Sum over translations. All but $O(n)$ end layers occur $n^4$ times on the left. For each $z$ any fixed site occurs at most once on the right. Moving bulk terms to the left gives

$$
 (1-e^{\kappa n}\alpha)\sum_i w_i p_i
 \le C(n,\kappa)m^3.
$$

The middle layer has depth at least $L/(4b_0)-O(1)$. Its joint TV distance is at most the sum of its disagreement probabilities. Mixtures over terminal strips obey the same bound by convexity. Averaging over two values of the first slice gives $\operatorname{TV}(q,Q)\le C'(1+L)^3 e^{-\kappa L/(4b_0)}$. Apply Corollary 2.

The fixed-cube hypothesis remains a serious infrared estimate. A large cell contains an increasing number of links. Coupling all of them under possibly rare imposed flux is precisely what a single-link or fixed-mesh estimate misses.

**Formal scope.** [BridgeAffinity.lean](checks/BridgeAffinity.lean#L88) proves the finite-sum cancellation and the [TV cross bounds](checks/BridgeAffinity.lean#L181) over an ordered field equipped with a nonnegative square root satisfying the squaring identity on nonnegative inputs. The measure-theoretic proof, trace estimates, continuum passage and (8) are outside that formalization.

## 5. A local spectral estimate and a logarithmic moment

The decay rate and the removal of the periodic boundary can be paid for separately. The first needs a rate of decay in maximal correlation. For the second, **any** $o(1)$ estimate in total variation will do. This distinction makes it possible to use a moment of a logarithm in a fixed physical neighborhood. No bound on a density ratio at every imposed boundary is needed for the moment.

### A two-dimensional subspace test

Let $\rho(X,Z)$ denote maximal correlation, the supremum of absolute covariance between centered unit $L^2$ functions of the two slices. Then

$$
 \lambda_1^M\le Z_M\,\rho(X,Z).
 \tag{9}
$$

Indeed let $\phi_0,\phi_1$ be real orthonormal transfer eigenfunctions for $1,\lambda_1>0$, and $p(x)=K_M(x,x)/Z_M$ the common slice density. Set $u_{ij}=\phi_i\phi_j/p$. On centered real functions in $L^2(p)$, the covariance quadratic form of a common slice test $f$ is

$$
 Z_M^{-1}\operatorname{Tr}(f T^d f T^e)
 = Z_M^{-1}\sum_{i,j}\lambda_i^d\lambda_j^e
        |\langle\phi_i,f\phi_j\rangle|^2.
$$

Use bounded tests first. Retaining the four terms with $i,j\le1$ bounds this form below by $\lambda_1^M/Z_M$ times the form of
$\tfrac12(u_{11}-u_{00})^{\otimes2}+2u_{01}^{\otimes2}$.
Both generating vectors are centered and bounded at fixed mesh by continuity and strict positivity of $p$. This operator has rank at most two and trace

$$
 \frac12\int\frac{(\phi_0^2+\phi_1^2)^2}{p}\,dx\ge 2.
$$

Testing a top eigenvector gives (9). Consequently if $\operatorname{TV}(q,Q)=o(1)$ and $\rho(X,Z)\le e^{-(m-o(1))L}$, (7) gives $Z_M-1=o(1)$, (9) gives the required physical rate, and §3 proves a gap at least $m$. In general maximal correlation alone is dimension insensitive. For $N$ independent pairs of fair signs of correlation $\epsilon$, the nonconstant singular values of the product channel are powers $\epsilon^j$ with $j\ge1$. Yet the product of the pairwise affinities against independent signs tends to zero when $N\epsilon^2\to\infty$.

### Precisely which estimates suffice

Use the cells of §4. Order the $O((1+L)^3)$ pieces $X_i$ of the first slice, each consisting of the spatial links based in one cell. Let $P_i=(X_1,\ldots,X_{i-1})$. Around each $X_i$ take a fixed-radius cell cube $U_i$ including its cell, with one-cell outer shell $S_i$. Write $B_i$ for the coordinates of the prefix inside $U_i$, and use $S_i$ also for the shell variables. Define on the actual equilibrium sample

$$
 J_i=\log\frac{p(X_i\mid B_i,S_i)}{p(X_i\mid B_i)}.
 \tag{10}
$$

All densities of the selected links use the same product Haar reference. The conditioning for (10) lives in a fixed neighborhood. No supremum over values of $B_i,S_i$ occurs.

**Theorem 4.** The following two hypotheses, uniform along the chosen mesh and volume limits, imply a strictly positive physical mass gap.

* On the cell torus, update all unpinned variables in a translate of $\{1,\ldots,r\}^4$ by their Gibbs conditional law, at rate one for each translate. Here $r$ is fixed. For the empty pin and almost every value of each prefix pin $P_i$, the nonnegative heat-bath generator on the remaining variables has $L^2$ gap at least $\eta>0$. A sufficient condition using only fixed windows is given below.
* The positive parts $(J_i)_+$ have uniformly integrable cubes as $i$, the spacing and the volume vary. For example a bounded moment of order $3+\delta$ with $\delta>0$ suffices. More precisely it suffices that $\sum_i\Pr(J_i>cL)=o(1)$ at every fixed $c>0$.

The generator in this hypothesis runs in auxiliary resampling time. Its rate does not set the physical time unit. The result follows from the next three steps.

### Step 1. From a finite window to a whole-torus resampling gap

In any of the pinned laws write $E_j$ for a block conditional expectation, $D_j=I-E_j$ and $\mathcal L=\sum_j D_j$. Take a window $W$ of $n^4$ consecutive block origins. Let $\mathcal L_W=\sum_{j\in W}D_j$. It suffices that in every translated window, conditional on the outside of its union of blocks,

$$
 \mathcal L_W^2\ge\gamma \mathcal L_W,\qquad
 \gamma>\epsilon,\qquad
 \epsilon=\sum_{0<\|h\|_\infty\le r}
 \left[1-\prod_{\nu=1}^4 (1-|h_\nu|/n)_+\right].
 \tag{11}
$$

Here $n$ is fixed and the large torus has more than $2(n+r)$ cells per direction. The exterior and prefix values must be covered almost surely, with a common constant. This is a conditional estimate in a window of side $n+r-1$ cells. It is a substantive hypothesis even when $n$ is large, since the admissible lower bound must beat the surface loss $\epsilon\le 4r(2r+1)^4/n$.

To prove the implication, average (11) over the exteriors and sum over windows, dividing by $n^4$. For $d_i=\|D_i f\|^2$, $b_{ij}=\operatorname{Re}\langle D_i f,D_j f\rangle$, the weighted sum $\sum_{ij}w_{ij} b_{ij}$ is at least $\gamma\sum_i d_i$, with $w_{ij}$ the fraction of windows through $i$ that also contain $j$. For nearby pairs it is the product in (11). For pairs farther than $r$, no plaquette connects the two blocks. Their conditional expectations commute, giving $b_{ij}=\|D_iD_j f\|^2\ge0$. For nearby pairs $2b_{ij}\ge-d_i-d_j$. Symmetry now gives

$$
 \|\mathcal L f\|^2 =\sum_{ij}b_{ij}
 \ge(\gamma-\epsilon)\sum_i d_i.
$$

This scalar step is [WilsonGap.local_to_global](checks/WilsonGap.lean#L35). The null space consists of constants since the conditional densities are strictly positive at every finite cutoff, and the blocks cover all unpinned links. Indeed a common fixed function is independent of each covered coordinate under the equivalent finite product measure. Spectral calculus gives $\eta=\gamma-\epsilon$.

### Step 2. A deterministic bound on support growth

A parallel sweep gives a convenient substitute for Poisson clocks. Use $p_0\le D_0+1$ colors for the block origins with $D_0=(2r+1)^4-1$ bounding the number of neighbors within sup distance $r$. Apply each $E_j$ once in color order to obtain the contraction $V$. For centered inputs,

$$
 \|V\|_0\le\theta=D_0/\sqrt{D_0^2+\eta}<1.
 \tag{12}
$$

For completeness, if $g_j=E_j g_{j-1}$ in the chosen order, then $\sum_j\|g_j-g_{j-1}\|^2=\|g_0\|^2-\|Vg_0\|^2$. Just after step $i$, $D_i g_i=0$. Later commuting steps cannot increase its norm and each later neighboring step increases it by at most $\|g_j-g_{j-1}\|$. Squaring and summing charges at most $D_0^2$ times the lost norm squared. Apply the gap to $Vg_0$. This is the projection argument of the [detectability lemma](https://arxiv.org/abs/1602.01210), valid here on Hilbert spaces of functions.

A color can enlarge the support of a function by at most $r+1$ cells. Its disjoint blocks have no interactions with each other. For $k=\lfloor L/(16b_0 p_0(r+1))\rfloor$ and sufficiently large $L$, applying $V^k$ to a function of $Z$ keeps the support away from the first slice and each fixed $U_i$. In any prefix law and for any bounded $g(X_i),h(Z)$,

$$
 \mathbb E[g h]=\mathbb E[g\, V^k h].
 \tag{13}
$$

At each step the projection fixes the current function or fixes $g$, so the pairing is unchanged. The same holds with $g$ on the entire first slice in the unpinned law. Consequently $\rho(X,Z)\le\theta^k$. Write $m=-\log\theta/(16b_0p_0(r+1))>0$.

### Step 3. Converting the local moment into vanishing total variation

Condition on a prefix $P_i$. For almost every $x$ drawn from the conditional law of $X_i$, let $f_x$ be the density of the exterior of $U_i$ given $X_i=x$, relative to its law given the prefix alone. Lift it to a function on the pinned torus. By the spatial Markov property and Bayes' formula,

$$
 f_x=\frac{p(x\mid B_i,S_i)}{p(x\mid P_i)}.
$$

Indeed the exterior and $B_i$ include the full prefix. Under the joint draw, $\log f_{X_i}=J_i+\log[p(X_i\mid B_i)/p(X_i\mid P_i)]$. The exponential of the second summand has mean one by integrating first with respect to $X_i$ given $P_i$. Thus $\Pr(\log f_{X_i}>cL)\le\Pr(J_i>cL/2)+e^{-cL/2}$.

By (13) the conditional expectation of $h(Z)$ given $X_i=x$ is $\int f_x V^k h$ in the pinned law, since $V^k h$ depends only on the exterior. Take $0\le h\le1$ and cut $f_x$ at $K=e^{cL}$. The part below $K$ has $L^2$ norm at most $\sqrt K$. Pair it with $V^k(h-\mathbb E h)$ and use (12). The remaining contribution is bounded by $\int f_x{\bf1}_{f_x>K}$. Taking the supremum and averaging over the actual prefix and $x$ gives

$$
 \mathbb E_{P_i}\operatorname{TV}\big(
  \mathcal L(X_i,Z\mid P_i),\,
  \mathcal L(X_i\mid P_i)\otimes\mathcal L(Z\mid P_i)\big)
 \le e^{cL/2}\theta^k+\Pr(J_i>cL/2)+e^{-cL/2}.
 \tag{14}
$$

Here $\mathcal L(\cdot\mid\cdot)$ denotes conditional law. For the supremum one may use a countable generating algebra on the compact slice. The expectation of the discarded integral is a joint probability, so there is no inverse probability of a rare pin.

The chain rule inequality for TV bounds $\operatorname{TV}(q,Q)$ by the sum of the left sides of (14). Expose $Z$ first and then the $X_i$, replacing conditional kernels starting at the last coordinate, so the prefixes still have their true law. Choose $0<c<2m$. The exponential terms absorb the cubic number of cells. Uniform integrability gives $L^3\sup_i\Pr(J_i>cL/2)\to0$. Thus (7) gives $Z_M\to1$ and (9) supplies the rate $m$. Section 3 finishes the proof.

The moment power three comes from the dimension of a spatial slice. The same argument in spacetime dimension $d$ uses uniform integrability of the $(d-1)$st powers. This is a sufficient tail condition, with no claim of necessity.

## 6. A test using only unpinned resampling

One can dispense with every pinned dynamical estimate in Theorem 4. Instead of asking for entropy contraction on all input densities, follow a single family of inputs made from the equilibrium Wilson state $\pi$.

Keep the unpinned parallel sweep $V$ and $k$ of Step 2. No spectral gap is assumed here. Let $Y$ be all links outside a fixed thickness tube of cells around the first slice, thick enough that $Y$ lies outside each $U_i$. For $x$ sampled from the first-slice marginal, take

$$
 f_{0,x}=\frac{d\pi(Y\mid X=x)}{d\pi(Y)},\qquad
 f_{j,x}=(V^*)^j f_{0,x},\qquad
 A_j=\mathbb E_x\int f_{j,x}\log f_{j,x}\,d\pi .
$$

Lift the initial density by the coordinate map to $Y$. These densities are bounded at each cutoff because the finite Wilson density is strictly positive and continuous.

**Proposition 5.** With $I$ in nats,

$$
 I(X;Z)\le A_k\le A_0=I(X;Y)\le\sum_i I(X_i;S_i\mid B_i)=\sum_i\mathbb E J_i .
 \tag{15}
$$

Indeed $V^k h(Z)$ only reads $Y$. Equation (13) with the entire first slice shows that drawing $x$, then a configuration from $f_{k,x}\pi$, and retaining $x,Z$ recovers exactly the original two-slice law. Data processing gives the first bound. Conditional expectations decrease relative entropy by Jensen. For the last bound use the chain rule and

$$
 I(X_i;Y\mid P_i)\le I(X_i;Y,P_i\setminus B_i\mid B_i)
 \le I(X_i;S_i\mid B_i).
$$

The shell screens the exterior once the inner prefix is fixed. Prefix coordinates on the shell may be included in the output of that channel.

Consequently it suffices to prove that $\sum_i\mathbb E J_i\le e^{o(L)}$ and that, for some $\delta>0$,

$$
 \frac1k \sum_{j=0}^{k-1}\frac{A_j-A_{j+1}}{A_j}\ \ge\ \delta .
 \tag{16}
$$

If some $A_j=0$, no further estimate is needed at that cutoff. Otherwise multiplication gives $A_k\le A_0 e^{-\delta k}$. Even at one step the loss has an exact meaning. For a block projection $E$ the decrease of entropy of $f$ equals $\int f\log(f/Ef)\,d\pi$, by conditional expectation. Sum these nonnegative contributions over a sweep and average over $x$. The calculation uses neither a chosen value for a rare pin nor a spectral gap of an unobserved sector. Uniform bounds are understood for sufficiently fine meshes at each sufficiently large chosen volume. A positive density of sweeps with fixed fractional loss suffices.

**What failure forces.** Fix a volume subsequence with a common continuum limit as above. If it has no gapped component and the subexponential initial bound holds, the left side of (16) tends to zero in volume after taking mesh limsup (count a zero-entropy termination as success). Otherwise pass to the successful volumes and mesh subsequences and apply Corollary 2. Hence almost every sweep in this linear-size interval loses a vanishing fraction of the information, in the sense that the fraction losing any fixed positive proportion tends to zero. This targets the actual surviving densities. It does not suffice to find one slowly changing vector of the auxiliary dynamics.

For comparison, [Caputo and Parisi, Theorem 2.3](https://arxiv.org/abs/2004.10574) gives entropy factorization under strong spatial mixing assumptions. We have no such uniform input along the Wilson tuning. The [phase-averaged information estimate in the repository](../../relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/flagships/physics-adelic-rg/dynamical-adelic-renormalization/Dynamical-Adelic-Renormalization.tex#L1601) uses conditional independence on distinct random islands and a tail bound on their sizes. No such decomposition of these Wilson link variables is supplied there.

## 7. An exact test for one component when the mixture fails

The previous tests control a whole equilibrium limit. They could fail solely because the unselected state remembers a phase. For example a mixture of two constant signs has perfect distant memory even when one tensors each component with the same gapped theory. The following alternative keeps the existential quantifier in the problem.

Fix one limiting hierarchy with compact character space $\mathcal X$ and full-support law $\nu$. Use the [ground algebra and character evaluations](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/main/YM/Phase/Mixture.lean#L57-L91), [long-time word products](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/main/YM/Ground/Moments.lean#L130-L140) and [one-dimensional zero-energy space in each character](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/main/YM/EveryPhase/Vacuum.lean#L137-L152). These inputs matter. A merely measurable disintegration almost everywhere would not justify a claim about a null character.

Take finite complex linear combinations $F$ of positive-time OS words with strictly separated ordered points. Use all labels, all arities and all such combinations, including the empty word. Their images are total in each OS reconstruction. Indeed one can smear on compact ordered chambers by Riemann sums since the reflected inner-product kernel is continuous there, and these smeared words generate the OS space. One can equally use a common dense test list. Put $T_\xi=e^{-\tau H_\xi}$ for a single fixed physical $\tau>0$, $s=e^{-m\tau}$, $m>0$, and

$$
 C_{\xi,F}(t)=\langle F,e^{-tH_\xi}F\rangle_\xi,\qquad
 b_F(\xi)=(1+s)C_{\xi,F}(\tau)-C_{\xi,F}(2\tau)-s C_{\xi,F}(0).
$$

These are continuous functions of the character by the separated-word rules. No estimation of a disconnected constant is needed.

**Theorem 6.** There is a character with no spectrum in $(0,m)$ if and only if for every finite list $\mathcal F$ of these linear combinations,

$$
 \lim_{n\to\infty}
 \left(\int_{\mathcal X}\exp\left[-n\sum_{F\in\mathcal F}
                 (b_F(\xi))_+\right]d\nu(\xi)\right)^{1/n}=1.
 \tag{17}
$$

The number on the left is determined by the **unselected** Wilson moments in their prescribed order of limits.

**Proof.** The quadratic form is that of $(T_\xi-sI)(I-T_\xi)$. It vanishes at zero energy and at $m$, is strictly positive on $(0,m)$ and negative above $m$. The spectral theorem and density show that nonpositivity on the whole linear span is equivalent to exclusion of this interval. A single field or a list of individual monomials need not see a positive direction. The sets $\{b_F\le0\}$ are closed. For a finite list write $\Phi=\sum_F(b_F)_+$. The limit in (17) is $e^{-\min\Phi}$ by compactness and positive measure of every open neighborhood of a minimizer. Thus (17) is precisely the finite intersection property. Compactness supplies one character for all lists, even if the set of such characters has zero measure.

To compute the joint polynomial moments of the $b_F$, expand each factor into separated Euclidean words. Place each **whole** word in its own time slab, keeping all its internal separations fixed. Send the gaps between successive slabs to infinity in the mixed hierarchy. The ground algebra formula gives the vacuum expectation of the product of the compressed word operators. Equivalently, the intervening heat operators converge strongly to the projection onto the mixed zero-energy space, and each fixed slab acts by a bounded operator. The character representation makes this expectation the integral of the **product** of the corresponding component correlations. Taking the product of separately averaged words would lose exactly this information.

Concretely, at each fixed placement recover the smooth off-diagonal mixed kernel by taking the mesh and volume limits on smooth separated tests, then shrinking mollifiers. Take the slab-separation limit after that. Joint moments determine the compactly supported joint distribution, by polynomial approximation on a box containing its support (bounds can also be obtained from even moment roots). Thus first approximate the integrand for fixed $n$, and only then take the outer root limit. There is no exchange of a growing replica count with a lattice limit. This proves the assertion.

The theorem concerns the spectrum in a character of the specified hierarchy. When using supplementary ultraviolet conclusions stated only for a designated character or refinement, one must retain those conclusions on the same character. A separate full-measure assertion need not hold at a null minimizer. A sufficient strengthening is a common positive lower bound, over finite lists, on the probability that every $b_F\le0$ in that list. For a countable total list continuity of probability from above then gives positive measure of acceptable characters, hence intersection with any specified full-measure set.

### One fixed open region suffices

In a Wightman component one can confine all the positive-time words $F$ in (17) to any one nonempty open ball with closure strictly in positive Euclidean time. This restricts the individual preparations. The relative translation by $\tau$ and the large separations used to extract products still have their stated meanings.

To see this, fix an ordered label list and join a configuration strictly inside the ball by a straight line to any target in the ordered positive-time chamber. The time inequalities are strict and convex. Along this line the point-word vector $v(t)$ has a jointly real analytic kernel $K(s,t)=\langle v(s),v(t)\rangle$ locally near each point of the diagonal. Indeed the reflected list followed by the positive list has strictly ordered imaginary times. In successive differences the Wightman spectral condition places the Fourier support in a product of closed energy cones, with the sign determined by the Fourier convention. Strictly positive time gaps give exponential damping on that support, persisting under small complex changes of all coordinates. More explicitly, cut off smoothly to a slightly larger cone outside a bounded neighborhood in each momentum variable. The damped exponential and its derivatives in the coordinates then depend holomorphically as Schwartz tests locally, so pairing with the tempered distribution gives the assertion. Use recovery of the Euclidean correlations at ordered imaginary times.

Here is the Hilbert-space step. Near a parameter $t_0$ write
$K(t_0+s,t_0+t)=\sum_{i,j}a_{ij}s^it^j$. The $n$th forward differences of $v$ at $t_0$, divided by $n!h^n$, converge in norm as $h\to0$. Inner products of two such differences with independent steps converge to $a_{nn}$ by the scalar mixed difference formula, which proves the Cauchy property. Denote the limits by $v_n$. Then $\langle v_i,v_j\rangle=a_{ij}$. Absolute convergence on a smaller polydisc gives $\|v_n\|\le C R^{-n}$ for some $R>0$. Expanding the squared norm of $v(t_0+t)-\sum_n v_n t^n$ using $K$ and its one-variable derivatives gives zero for $|t|<R$. Consequently every scalar pairing with $v(t)$ is real analytic. A vector orthogonal to the ball words gives zero on an initial open interval and hence at the target. Density follows. Rational points, rational complex coefficients and a countable graded basis suffice by continuity.

This argument imposes no fixed bound on the number of insertions, labels or linear combinations. It permits restricting the physical preparation size. A uniform lower bound on how well conditioned these analytic continuations are has not been used.

## 8. Status and checks

The first quantitative targets are (8), the pair (10)–(11) with the moment condition of Theorem 4, or the initial bound and (16). They are alternatives. Equation (17) is the exact fallback when a mixture retains long-range order. **None of these estimates or the all-list condition has been established for the running four-dimensional Wilson measure here.** In particular the proof does not claim a solution of the Millennium problem.

The two finite Lean lemmas were elaborated and replayed by leanchecker in the shared Lean 4.36 workspace. The [small matrix checks](checks/check_wilson_bridge.py) test (2)–(5), (7), (9) and the four thermal contributions for 120 deterministic random examples of odd and even period. These checks concern finite algebra. The continuum proof is written mathematics.
