# Five Fronts from ATG Causal-Diamond Prices: Einstein Balance, Expander Elimination, Adelic Order-Blindness, UV–IR Curvature, and the 4-Port Tetrahedral 2-Design

Building directly on [`ATG-Causal-Diamond-Curvature-Probe.md`](ATG-Causal-Diamond-Curvature-Probe.md) and [`Spacetime-and-Gravity-from-Communication-Constraints.tex`](Spacetime-and-Gravity-from-Communication-Constraints.tex) (Paper 25), this document develops all five extensions of the scale-free ATG causal-diamond price ratio $\Phi_k / \Phi_2$—each verified in [`verify_atg_five_fronts.py`](verify_atg_five_fronts.py) (5/5 PASS).

---

## Front 1: ATG Sharing-Budget Balance $\implies$ Einstein's Field Equations

In [`ATG-Causal-Diamond-Curvature-Probe.md`](ATG-Causal-Diamond-Curvature-Probe.md) Corollary 4.1, positive Einstein energy density $G(u,u) > 0$ creates a **3-party sharing discount** on the midpoint slice $D_{1/2}$ of a proper-time-$\tau$ geodesic causal diamond:
$$\delta_{\mathrm{ATG}}(u) := 1 - \frac{4}{3\sqrt{3}}\,\frac{\langle \Phi_3(D_{1/2} \cap \Pi) \rangle}{\langle \Phi_2(D_{1/2}, \mathbf{n}) \rangle} = \frac{c^2 \tau^2}{288}\,G(u,u) + O(\tau^3).$$

### Theorem 1.1 (Covariant $\tau^D / \hbar$ Scaling Match & Einstein Balance)
Let $D(p,q)$ be a small geodesic causal diamond of proper duration $\tau$ along unit timelike tangent $u$ in $D = 4$ spacetime dimensions.
1. **Boundary ATG sharing-cell discount:** Using the waist area $A_{\mathrm{waist}} = \pi(c\tau)^2$ and Bridge 2's Margolus–Levitin/Bekenstein minimal cell area $A_{\mathrm{cell}} = 8\ell_P^2 = 8 G_N \hbar / c^3$, the total saved boundary sharing cells are:
   $$\Delta N_{\mathrm{ATG}}(u) := \delta_{\mathrm{ATG}}(u)\,\frac{A_{\mathrm{waist}}}{A_{\mathrm{cell}}} = \frac{\pi c^7 \tau^4}{2304\,G_N \hbar}\,G(u,u) + O(\tau^5).$$
2. **Bulk Margolus–Levitin transition budget:** The bulk energy inside the midpoint $3$-ball $V_3 = \frac{\pi}{6}(c\tau)^3$ is $E(u) = T(u,u)\,V_3$, bounding orthogonal transitions in proper time $\tau$ by:
   $$N_{\mathrm{ML}}(u) := \frac{2}{\pi\hbar}\,E(u)\,\tau = \frac{c^3 \tau^4}{3\hbar}\,T(u,u) + O(\tau^5).$$
3. **Exact $\tau^4 / \hbar$ cancellation & full 10-component Einstein equations:** Both $\Delta N_{\mathrm{ATG}}(u)$ and $N_{\mathrm{ML}}(u)$ scale identically as $\tau^4 / \hbar$ (and in general spacetime dimension $D \ge 3$, both scale identically as $\tau^D / \hbar$). Requiring that the matter-induced boundary sharing discount balance the bulk transition budget with universal dimensionless conversion $\kappa_{\mathrm{ATG}} = \frac{\pi^2}{96}$ and vacuum baseline $\Delta N_{\mathrm{vac}} = \frac{\pi c^7 \tau^4}{2304\,G_N\hbar}(-\Lambda)$,
   $$\Delta N_{\mathrm{ATG}}(u) - \Delta N_{\mathrm{vac}} = \frac{\pi^2}{96}\,N_{\mathrm{ML}}(u)$$
   for the 10 spanning unit timelike velocities ($e_0$ + Bridge 4's 9 explicit rational unit velocities), forces all 10 components of Einstein's field equations:
   $$G_{\mu\nu} + \Lambda g_{\mu\nu} = \frac{8\pi G_N}{c^4}\,T_{\mu\nu}.$$

*Honest hypothesis note:* As proved in Paper 25 (`bridge2_dynamical_identification_necessity`, `bridge4_lambda_invariance_necessity`), the single universal conversion constant $G_N$ (equivalently $\kappa_{\mathrm{ATG}}$) and the global vacuum baseline $\Lambda$ are independent physical inputs; what is forced identically is the $\tau^D/\hbar$ scaling match and the full tensor proportionality $G_{\mu\nu} + \Lambda g_{\mu\nu} \propto T_{\mu\nu}$ without invoking horizons or Unruh temperature.

---

## Front 2: Sublinear $k$-Terminal Sharing Cost $\implies$ Metric Doubling & Expander Elimination (Attacking Open Problem 3)

Paper 25 Open Problem (3) asks what operational principle eliminates expander graphs and forces a low-dimensional polynomial-growth spatial carrier without starting on a square torus.

For a connected graph (or geodesic metric space) $(X, d)$ and compact $K \subset X$, let $S_k(K) := \max_{x_1, \dots, x_k \in K} \mathrm{SMT}_d(x_1, \dots, x_k)$ denote the worst-case $k$-terminal Steiner/wire sharing cost inside $K$.

### Theorem 2.1 (Expander Lower Bound vs. Euclidean Sublinearity)
1. **Expanders and $r$-regular trees ($r \ge 3$):**
   - On an $r$-regular tree (or any graph of girth $> 2R$), placing $k = r(r-1)^{L-1}$ leaves in distinct depth-$L$ subtrees of $B(v_0, R)$ gives $k$ disjoint private paths of length $R - L$, so $S_k(B(v_0, R)) \ge k(R - L)$ (linear in $k$, exponential in $R$).
   - Without any girth assumption, on any $\Delta$-bounded-degree $h_0$-expander ($|B(v_0, R)| \ge (1+h_0)^R$), greedy $2\rho$-packing with $\rho = \frac{\ln(1+h_0)}{4\ln\Delta} R$ yields $k = \lfloor (1+h_0)^{R/2} \rfloor$ terminals pairwise at distance $> 2\rho$, forcing $S_k(B(v_0, R)) \ge k\rho = \Omega(k R)$.
2. **Euclidean / polynomial-growth spaces:**
   - In $\mathbb{R}^2$, OpenAI's ATG convex-hull half-perimeter is **uniformly bounded in $k$**: $\Phi_k^{\mathrm{hull}}(B_2(0, R)) \le \pi R$.
   - In $\mathbb{R}^d$, Few's theorem / dyadic routing gives **strictly sublinear** Steiner sharing cost $S_k(B_d(0, R)) \le C_d\,R\,k^{1 - 1/d}$.

### Theorem 2.2 (Sublinear $k$-Terminal Sharing Forces Metric Doubling and Polynomial Growth)
Suppose a connected geodesic metric space (or unweighted graph $(G, d)$ of maximum degree $\Delta$) obeys the **sublinear $k$-terminal sharing axiom**: there exist $C > 0$ and $\gamma \in (0, 1)$ such that for every ball $B(v_0, R)$ ($R \ge 1$) and every $k \ge 2$,
$$S_k(B(v_0, R)) \le C\,R\,k^{\gamma}.$$
Then $(X, d)$ is a **doubling metric space** with doubling constant $N \le (4C)^{1/(1-\gamma)}$ (for continuous geodesic spaces; for unweighted discrete graphs at $R \ge 5$, $\lfloor (R-1)/4 \rfloor \ge R/5$ gives $N \le (5C)^{1/(1-\gamma)}$), and any bounded-degree graph satisfying this axiom has **polynomial volume growth**:
$$|B(v_0, R)| \le (\Delta + 1) \cdot N^{\lceil \log_2 R \rceil}, \qquad d_{\mathrm{Assouad}} \le \log_2 N.$$
In particular, **every expander family and every negatively curved hyperbolic graph is eliminated.**

*Proof.* Let $\{x_1, \dots, x_k\} \subset B(v_0, R)$ be any maximal $R/2$-separated subset ($k \ge 2$). In a geodesic space the open balls $B(x_i, R/4)$ are pairwise disjoint (in an unweighted discrete graph, $B(x_i, \lfloor (R-1)/4 \rfloor)$ are pairwise disjoint). Any connected Steiner tree spanning $\{x_1, \dots, x_k\}$ must exit every such ball, contributing at least $R/4$ (resp. $\lfloor (R-1)/4 \rfloor$) edge length inside each disjoint ball. Hence
$$k \cdot \frac{R}{4} \le S_k(B(v_0, R)) \le C\,R\,k^\gamma \implies k^{1-\gamma} \le 4C \implies k \le (4C)^{1/(1-\gamma)}$$
(with $4C \to 5C$ for discrete graphs at $R \ge 5$). By maximality, $B(v_0, R)$ is covered by $k \le N$ balls of radius $R/2$. Iterating $\lceil \log_2 R \rceil$ times down to radius-$1$ balls (each of size at most $\Delta + 1$) yields $|B(v_0, R)| \le (\Delta + 1) \cdot N^{\lceil \log_2 R \rceil}$. $\square$

---

## Front 3: Adelic ATG Causal Diamonds Break Bridge 0's $\mathbb{F}_p$ Order-Blindness

In Paper 25 Bridge 0 (`order_blindness_rank_gap`), the two strictly positive integer operators $M_0 = p I_k$ ($\operatorname{rank}_{\mathbb{F}_p} M_0 = 0$) and $M_1 = (p+1) I_k$ ($\operatorname{rank}_{\mathbb{F}_p} M_1 = k$) induce identical causal orders, so pure causal order is completely blind to the $\mathbb{F}_p$-rank gap $k$.

### Theorem 3.1 (Adelic ATG Separation & Double-Ratio Factorization)
Under OpenAI's *Simultaneous Adelic Comparison and Arithmetic Tensor Geometry* (Dec 14, 2026) evaluated on three terminals at the vertices of an equilateral triangle on the midpoint causal-diamond slice $D_{1/2} \cap \Pi$:
1. **Breaking $\mathbb{F}_p$ order-blindness:** Realizing $n$ copies of the shared $k$-dimensional mod-$p$ identity tensor induced by $M_1$ vs. $M_0$ requires asymptotic total wire cost:
   $$\frac{1}{n} L_{\mathrm{adelic},3}(M_1^{\otimes n}, D_{1/2}) \ge k \log_2(p)\,\Phi_3^{(\infty)}(D_{1/2}) - o(1), \qquad L_{\mathrm{adelic},3}(M_0^{\otimes n}, D_{1/2}) = 0.$$
   For the Eisenstein prime $p = 3$ of Paper 25 §8 ($F_0 = \mathbb{Q}(\sqrt{-3})$, $\det G = -3$) and the 3-generation Standard Model Weyl register ($k = 45$), the mod-$3$ sharing cost is $45\log_2(3)\,\Phi_3^{(\infty)}(D_{1/2}) \approx 71.32\,\Phi_3^{(\infty)}(D_{1/2})$.
2. **Double-Ratio Factorization (Spacetime vs. Internal Matter):** Comparing 3-terminal to 2-terminal adelic costs cancels internal rank and isolates spacetime curvature, while comparing 3-terminal adelic cost to 1-bit archimedean cost cancels spacetime curvature and isolates internal $\mathbb{F}_p$-rank:
   $$\frac{L_{\mathrm{adelic},3}(M, D_{1/2})}{L_{\mathrm{adelic},2}(M, D_{1/2})} = \frac{3\sqrt{3}}{4}\left(1 - \frac{\tau^2}{288}\,G(u,u) + O(\tau^3)\right), \qquad \frac{L_{\mathrm{adelic},3}(M, D_{1/2})}{\Phi_3^{(\infty)}(D_{1/2})} = \operatorname{rank}_{\mathbb{F}_p}(M)\,\log_2 p.$$

*Honest limit:* In accordance with Paper 24 Theorem 1.3 and Paper 25 §8 (`sm_continuous_coupling_moduli_obstruction`), adelic ATG diamonds separate discrete $\mathbb{F}_p$-ranks and couple them multiplicatively to $\Phi_3^{(\infty)}$, but do not by themselves fix continuous gauge couplings $(g_3, g_2, g_1)$ or Yukawa masses.

---

## Front 4: Exact $O(\tau^4)/O(\tau^6)$ Curved-Diamond Series & Universal $[1, 3/2]$ UV–IR Bounds

On exact global de Sitter spacetime $\mathrm{dS}_4$ (constant curvature $+H^2$, $G_{00} = +3H^2$, $R_{00} = -3H^2$), the midpoint null condition $\cos(Hr) = 1/\cosh(H\tau/2)$ yields the **exact Gudermannian closed form** for every regular $k$-simplex ($k \in \{3, 4, 5\}$) inscribed in $D_{1/2}$:
$$H r = \arcsin\!\left(\tanh\frac{H\tau}{2}\right), \qquad \sin\!\left(\frac{H d_k}{2}\right) = \sqrt{\frac{k}{2(k-1)}}\tanh\!\left(\frac{H\tau}{2}\right).$$

### Theorem 4.1 (Exact Higher-Order Curvature Expansion & Universal $[1, 3/2]$ Envelope)
1. **Exact $O(\tau^2, \tau^4, \tau^6)$ series in terms of $G_{00} = 3H^2$:**
   - **Equilateral triangle ($k = 3$):**
     $$\frac{\Phi_3(\tau)/\Phi_2(\tau)}{3\sqrt{3}/4} = 1 - \frac{G_{00}}{288}\,\tau^2 + \frac{11\,G_{00}^2}{829440}\,\tau^4 + \frac{73\,G_{00}^3}{334430208}\,\tau^6 + O(\tau^8).$$
   - **Regular tetrahedron ($k = 4$):**
     $$\frac{\Phi_4(\tau)/\Phi_2(\tau)}{\sqrt{6}} = 1 - \frac{G_{00}}{216}\,\tau^2 + \frac{G_{00}^2}{31104}\,\tau^4 + \frac{17\,G_{00}^3}{78382080}\,\tau^6 + O(\tau^8).$$
   Notice the universal sign structure: the IR Einstein term $O(\tau^2)$ is **negative** for $G_{00} > 0$, while the quadratic-curvature correction $O(\tau^4)$ is **strictly positive** for both $G_{00} > 0$ and $G_{00} < 0$.
2. **Global monotonic UV–IR bounds:** Across all proper times,
   - On $\mathrm{dS}_4$ ($G_{00} > 0$): $\Phi_3(\tau)/\Phi_2(\tau)$ decreases strictly monotonically from $\frac{3\sqrt{3}}{4} \approx 1.2990$ at $\tau = 0$ to the **exact horizon floor $1.0000$** as $H\tau \to \infty$.
   - On $\mathrm{AdS}_4$ ($G_{00} < 0$, replacing $H \mapsto iH$): $\Phi_3(\tau)/\Phi_2(\tau)$ increases strictly monotonically from $\frac{3\sqrt{3}}{4}$ at $\tau = 0$ to the **exact hyperbolic/expander ceiling $3/2 = 1.5000$** as $H\tau \to \pi^-$.
   Every constant-curvature causal diamond therefore lies strictly inside the universal interval $[1, 3/2]$, with flat Minkowski space at $\frac{3\sqrt{3}}{4}$.

---

## Front 5: $D$-Dimensional $(\Phi_2, \Phi_3, \Phi_4)$ Hierarchy & Single-Tetrahedron 2-Design Unification

1. **General $D = d + 1$ spacetime dimensions ($d \ge 2$):** Averaging the $2$-plane sectional curvature $K_\Pi$ over all $\binom{d}{2}$ coordinate planes gives $\langle K_\Pi \rangle = \frac{2 G_{00}}{d(d-1)}$, so:
   $$\frac{\langle \Phi_3(D_{1/2} \cap \Pi) \rangle}{\langle \Phi_2(D_{1/2}, \mathbf{n}) \rangle} = \frac{3\sqrt{3}}{4}\left(1 - \frac{\tau^2}{48\,d(d-1)}\,G(u,u) + O(\tau^3)\right).$$
2. **Why $D = 4$ ($d = 3$) is uniquely special for 4-terminal sharing:** A single planar triangle ($k=3$) in $3$D space depends on orientation (mixing $G_{00}$ with traceless spatial Ricci $S_{mm}$ and electric Weyl $C_{0m0m}$). In contrast, $d = 3$ ($D = 4$) is the **minimal** spatial dimension supporting a non-planar regular tetrahedron ($k = 4$), which is an **exact spherical $2$-design** on $S^2$.

### Theorem 5.1 (Exact $\mathrm{SO}(3)$-Invariant Single-Tetrahedron Readout of $G(u,u)$)
Let $\{v_1, v_2, v_3, v_4\} \subset S^2$ be the unit vertices of **one single regular tetrahedron** at **any** spatial orientation inside the midpoint slice $D_{1/2} \subset \Sigma_0$ of a $4$D curved causal diamond. Define half the tetrahedral $1$-skeleton perimeter $\Phi_4^{\mathrm{tet}} := \frac{1}{2}\sum_{1 \le a < b \le 4} d_{\Sigma_0}(r(v_a)v_a, r(v_b)v_b)$ and the radial diameter $\Phi_2^{\mathrm{tet}} := \frac{1}{2}\sum_{a=1}^4 r(v_a)$. Then:
1. **Exact spherical $2$-design identities (100% $\mathrm{SO}(3)$-invariant, zero averaging needed):**
   $$\sum_{a=1}^4 R_{0 v_a 0 v_a} = \frac{4}{3}\,R_{00}, \qquad \sum_{1 \le a < b \le 4} R_{ikjl}\,v_a^k v_a^l v_b^i v_b^j = \frac{16}{9}\,G_{00}.$$
2. **Exact scale-free Einstein-density readout from one 4-port tetrahedral junction:**
   $$\Phi_4^{\mathrm{tet}}(D_{1/2}) = \sqrt{6}\,\tau\left(1 + \frac{\tau^2}{72}\,R_{00} - \frac{\tau^2}{216}\,G_{00} + O(\tau^3)\right), \qquad \Phi_2^{\mathrm{tet}}(D_{1/2}) = \tau\left(1 + \frac{\tau^2}{72}\,R_{00} + O(\tau^3)\right),$$
   $$\implies \quad \frac{\Phi_4^{\mathrm{tet}}(D_{1/2})}{\Phi_2^{\mathrm{tet}}(D_{1/2})} = \sqrt{6}\left(1 - \frac{\tau^2}{216}\,G(u,u) + O(\tau^3)\right).$$

This directly unifies **Bridge 1** (the 4-port tetrahedral junction), **Bridge 2** (the 4-valent spin-$1/2$ quantum tetrahedron), and **Bridge 4** (scale-free $G(u,u)$ curvature readout) into a single orientation-independent observable—with $4/3\times$ stronger $G_{00}$ sensitivity than the planar triangle ($1/216$ vs. $1/288$).

---

## Verification

Run `python3 papers/25-Spacetime-and-Gravity-from-Communication-Constraints/verify_atg_five_fronts.py` (passes 5/5 checks covering symbolic $\tau^4/\hbar$ cancellation, tree/expander lower bounds and doubling thresholds, mod-$p$ rank-gap separation for $p \in \{2,3,5\}$, exact $O(\tau^2, \tau^4, \tau^6)$ Gudermannian series and $\mathrm{dS}_4/\mathrm{AdS}_4$ monotonicity, and 10 random $\mathrm{SO}(3)$ rotations of the single-tetrahedron 2-design to $10^{-13}$).
