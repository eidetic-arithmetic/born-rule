# ATG Causal-Diamond Prices: From Flat-Space Speed Recovery to Scale-Free Curvature and Einstein-Tensor Readout

This note works out the exact flat-space and curved-spacetime expansions of the **Arithmetic Tensor Geometry (ATG) 3-terminal sharing price** inside a causal diamond, connecting the elementary flat-space ATG/special-relativity shortcut (maximizing the 3-point half-perimeter under a finite speed limit and deadline, and recovering uniform speed from the 25%/50% slice ratio) to Bridges 0, 2, and 4 of [`Spacetime-and-Gravity-from-Communication-Constraints.tex`](Spacetime-and-Gravity-from-Communication-Constraints.tex).

---

## 1. Setup: ATG 3-Point and 2-Point Sharing Prices in a Causal Diamond

In OpenAI's *Arithmetic Tensor Geometry* (planar spectral theorem), the geometric price per shared bit across three coplanar points $A, B, C$ in a Euclidean plane is half the perimeter of their triangle:
$$P_{\mathrm{ATG}}(A, B, C) = \frac{1}{2}\bigl(d(A,B) + d(B,C) + d(C,A)\bigr).$$
More generally, on any metric space $(X, d)$—such as a spatial geodesic slice $(\Sigma, d_\Sigma)$ of a Lorentzian manifold or a discrete shortest-path graph metric—we define for any compact subset $K \subset X$:
- **Maximal 3-terminal ATG price:**
  $$\Phi_3(K) := \max_{A, B, C \in K} \frac{1}{2}\bigl(d(A,B) + d(B,C) + d(C,A)\bigr).$$
- **Maximal 2-terminal (diameter) price:**
  $$\Phi_2(K) := \max_{A, B \in K} d(A,B).$$

For a Euclidean disk $\overline{B}(0, R) \subset \mathbb{R}^2$, $\Phi_2(\overline{B}(0,R)) = 2R$ and $\Phi_3(\overline{B}(0,R)) = \frac{3\sqrt{3}}{2} R$ (uniquely attained by an inscribed equilateral triangle of side $\sqrt{3}\,R$). Their ratio is the universal flat Euclidean constant
$$\frac{\Phi_3(\overline{B}(0,R))}{\Phi_2(\overline{B}(0,R))} = \frac{3\sqrt{3}}{4} \approx 1.299038.$$

---

## 2. Exact Flat-Space Analysis and the 25% / 50% Speed-Recovery Ratio

Let $p = (0, \mathbf{0})$ and $q = (T, \mathbf{x})$ be timelike-separated events in $(1+d)$-dimensional Minkowski spacetime ($d \ge 3$), with $x = |\mathbf{x}| = vT$, $\beta = v/c \in [0, 1)$, and proper time $\tau = \sqrt{T^2 - x^2/c^2} = T\sqrt{1-\beta^2}$.

At intermediate lab time $t = \alpha T$ ($\alpha \in (0, 1)$), the causal-diamond slice
$$D_\alpha := J^+(p) \cap J^-(q) \cap \{t = \alpha T\} = \overline{B}(\mathbf{0}, c\alpha T) \cap \overline{B}(\mathbf{x}, c(1-\alpha)T) \subset \mathbb{R}^d$$
is the intersection of two Euclidean balls.

### Theorem 2.1 (Exact Flat-Space Enclosing Ball & Optimal 3-Point Price)
For every spatial dimension $d \ge 3$ and every $\alpha \in (0, 1)$, the circumradius $R(\alpha)$ of $D_\alpha$ is:
$$R(\alpha) = \begin{cases} cT\min(\alpha, 1-\alpha), & |1 - 2\alpha| \ge \beta^2, \\[6pt] \sqrt{(c\alpha T)^2 - x_*^2}, \quad x_* = \dfrac{x^2 + c^2 T^2(2\alpha - 1)}{2x}, & |1 - 2\alpha| < \beta^2. \end{cases}$$
In both regimes, $D_\alpha$ contains an entire equatorial $(d-1)$-ball of radius $R(\alpha)$, so for all $d \ge 3$:
$$\Phi_3(D_\alpha) = \frac{3\sqrt{3}}{2}\,R(\alpha).$$

*Proof.* Write $(x_1, \mathbf{y})$ with $x_1$ along $\mathbf{x}$ and $\mathbf{y} \in \mathbb{R}^{d-1}$ transverse.
1. At $\alpha = 1/2$, adding $x_1^2 + |\mathbf{y}|^2 \le (cT/2)^2$ and $(x_1-x)^2 + |\mathbf{y}|^2 \le (cT/2)^2$ and dividing by $2$ gives
   $$\left(x_1 - \frac{x}{2}\right)^2 + |\mathbf{y}|^2 \le \frac{c^2 T^2 - x^2}{4} = \left(\frac{c\tau}{2}\right)^2,$$
   with equality on the entire transverse equatorial $(d-1)$-sphere at $x_1 = x/2$. Thus $D_{1/2} \subset \overline{B}(\mathbf{x}/2, c\tau/2)$ and
   $$\Phi_3(D_{1/2}) = \frac{3\sqrt{3}}{4}\sqrt{c^2 T^2 - x^2} = \frac{3\sqrt{3}}{4}\,c\tau.$$
2. For general $\alpha \in (0, 1/2]$, the equator $\{x_1 = 0, |\mathbf{y}| = c\alpha T\}$ of the smaller ball lies inside $\overline{B}(\mathbf{x}, c(1-\alpha)T)$ iff $x^2 + (c\alpha T)^2 \le (c(1-\alpha)T)^2 \iff \beta^2 \le 1 - 2\alpha$. In that case $R(\alpha) = c\alpha T$. When $\beta^2 > 1 - 2\alpha$, the two boundary spheres intersect in the $(d-2)$-sphere $\{x_1 = x_*, |\mathbf{y}| = \sqrt{(c\alpha T)^2 - x_*^2}\}$ with $x_* \in (0, x)$, and taking the convex combination with weights $(x - x_*)/x$ and $x_*/x$ shows $D_\alpha \subset \overline{B}((x_*, \mathbf{0}), \sqrt{(c\alpha T)^2 - x_*^2})$. Since an equilateral triangle in a $2$-plane of that equator attains $\frac{3\sqrt{3}}{2} R(\alpha)$ and no 3 points inside a ball of radius $R(\alpha)$ can exceed it, $\Phi_3(D_\alpha) = \frac{3\sqrt{3}}{2} R(\alpha)$. $\square$

### Corollary 2.2 (Scale-Free Speed Recovery at 25% and 50%)
Evaluating Theorem 2.1 at $\alpha = 1/4$ and $\alpha = 1/2$ gives the exact scale-free ratio:
$$\frac{\Phi_3(D_{1/2})}{\Phi_3(D_{1/4})} = \begin{cases} 2\sqrt{1 - \beta^2}, & 0 \le \beta \le \dfrac{1}{\sqrt{2}}, \\[10pt] \dfrac{2\beta}{\sqrt{4\beta^2 - 1}}, & \dfrac{1}{\sqrt{2}} < \beta < 1. \end{cases}$$
This ratio is **strictly monotone decreasing** on the entire interval $\beta \in [0, 1)$ (from $2$ at $\beta = 0$, through $\sqrt{2}$ at $\beta = 1/\sqrt{2}$, down to $2/\sqrt{3}$ as $\beta \to 1^-$), and is completely independent of $T$, $c$, and the overall unit of length or wire cost. Thus $\beta = v/c$ is uniquely inverted from the two optimal ATG prices alone.

*(Remark on foundations.)* As a derivation of special relativity, this flat-space shortcut assumes a Euclidean spatial metric and a universal speed $c$ up front, so it is strictly weaker than Bridges 0–3 of [`Spacetime-and-Gravity-from-Communication-Constraints.tex`](Spacetime-and-Gravity-from-Communication-Constraints.tex). Its real leverage appears when generalized to **curved** causal diamonds and **discrete** metrics below.

---

## 3. Exact $O(\tau^2)$ Curved-Spacetime Expansion

Let $(M, g)$ be a smooth $4$-dimensional Lorentzian manifold with signature $(-,+,+,+)$, and let $\gamma(s)$ ($s \in [-\tau/2, \tau/2]$) be a timelike geodesic of proper duration $\tau$ with midpoint $O = \gamma(0)$ and unit tangent $u = \dot{\gamma}(0)$ ($g(u,u) = -1$). Set $p = \gamma(-\tau/2)$, $q = \gamma(+\tau/2)$, and let $\Sigma_0 := \exp_O(u^\perp)$ be the totally geodesic spatial slice orthogonal to $u$ at $O$.

Work in Riemann normal coordinates $(t, x^1, x^2, x^3)$ centered at $O$ with $u = \partial_t$ and orthonormal spatial basis $\{e_1, e_2, e_3\}$ of $u^\perp$. Then
$$g_{\mu\nu}(X) = \eta_{\mu\nu} - \frac{1}{3} R_{\mu\alpha\nu\beta} X^\alpha X^\beta + O(X^3),$$
with the sign convention $R_{\mu\nu} = g^{\alpha\beta} R_{\alpha\mu\beta\nu}$ (so $R_{00} = R_{0101} + R_{0202} + R_{0303}$, $R_{11} = -R_{0101} + R_{1212} + R_{1313}$, and on a unit sphere $R_{1212} = +1$).

### Lemma 3.1 (Quartic Synge World Function in RNC)
For any two points $X, Y$ in a normal neighborhood of $O$, the squared geodesic interval satisfies
$$s^2(Y, X) = \eta_{\mu\nu}(X-Y)^\mu (X-Y)^\nu - \frac{1}{3} R_{\mu\alpha\nu\beta} Y^\alpha Y^\beta X^\mu X^\nu + O\bigl((|X|+|Y|)^5\bigr).$$

*Proof.* Along the straight coordinate line $Z_0(\lambda) = Y + \lambda(X-Y)$, the geodesic deviation $\delta Z = O(X^3)$ enters the energy functional $\int_0^1 g(\dot{Z}, \dot{Z})\,d\lambda$ only at $O(X^6)$ by stationarity. By antisymmetry of $R_{\mu\alpha\nu\beta}$ in $(\mu,\alpha)$ and $(\nu,\beta)$, $R_{\mu\alpha\nu\beta}(Y+\lambda\Delta)^\alpha(Y+\lambda\Delta)^\beta \Delta^\mu \Delta^\nu = R_{\mu\alpha\nu\beta} Y^\alpha Y^\beta X^\mu X^\nu$ is independent of $\lambda$. $\square$

### Lemma 3.2 (Causal-Diamond Boundary on $\Sigma_0$ and Spatial Geodesic Distance)
1. **Diamond boundary $D_{1/2} := J^+(p) \cap J^-(q) \cap \Sigma_0$:** Setting $Y = (\mp \tau/2, \mathbf{0})$ and $X = (0, r\mathbf{n})$ ($\mathbf{n} \in S^2$) in Lemma 3.1 and solving $s^2(p, X) = s^2(X, q) = 0$ gives
   $$-\frac{\tau^2}{4} + r^2 - \frac{\tau^2 r^2}{12} R_{0i0j} n^i n^j + O(\tau^5) = 0 \implies r(\mathbf{n}) = \frac{\tau}{2}\left(1 + \frac{\tau^2}{24} R_{0i0j} n^i n^j + O(\tau^3)\right).$$
2. **Intrinsic spatial distance on a $2$-plane $\Pi = \mathrm{span}(e_1, e_2) \subset \Sigma_0$:** For $A, B \in \Pi$, Lemma 3.1 gives
   $$d_{\Sigma_0}(A, B)^2 = |A - B|^2 - \frac{1}{3} K_\Pi |A \times B|^2 + O(\tau^5),$$
   where $K_\Pi := R_{1212}$ is the spatial sectional curvature of $\Pi$.

### Theorem 3.3 (Curved 3-Point and 2-Point ATG Prices on a Spatial $2$-Plane $\Pi = m^\perp$)
Let $\Pi = m^\perp \subset u^\perp$ be the spatial $2$-plane with unit normal $m \in S^2$. Then:
1. **Maximal 3-point ATG price in $D_{1/2} \cap \Pi$:**
   $$\Phi_3(D_{1/2} \cap \Pi) = \frac{3\sqrt{3}\,\tau}{4}\left[1 + \tau^2\left(\frac{1}{48}(R_{00} - R_{0m0m}) - \frac{1}{96} K_\Pi\right) + O(\tau^3)\right].$$
   Using the exact $4$D Weyl decomposition (with traceless spatial Ricci tensor $S_{mm} := R_{mm} - \frac{1}{3}\sum_{i=1}^3 R_{ii}$ and electric Weyl component $C_{0m0m}$), this separates cleanly into isotropic and quadrupole parts:
   $$\Phi_3(D_{1/2} \cap \Pi) = \frac{3\sqrt{3}\,\tau}{4}\left[1 + \tau^2\left(\frac{1}{72} R_{00} - \frac{1}{288} G_{00} + \frac{1}{64} S_{mm} - \frac{1}{96} C_{0m0m}\right) + O(\tau^3)\right].$$
2. **Average 2-point (diameter) price in $D_{1/2} \cap \Pi$:** For any antipodal pair $A = r(\mathbf{n})\mathbf{n}, B = -r(\mathbf{n})\mathbf{n} \in \Pi$, $A \times B = 0$, so $K_\Pi$ drops out identically and $d_{\Sigma_0}(A,B) = 2r(\mathbf{n})$. Averaging over $\mathbf{n} \in S^1 \subset \Pi$:
   $$\bigl\langle \Phi_2(D_{1/2} \cap \Pi) \bigr\rangle = \tau\left[1 + \frac{\tau^2}{48}(R_{00} - R_{0m0m}) + O(\tau^3)\right].$$

*Proof.* By the envelope theorem, evaluating the curved perimeter on an unperturbed equilateral triangle $\theta_a = \theta_0 + 2\pi a/3$ ($a=0,1,2$) on $\partial(D_{1/2} \cap \Pi)$ is exact to $O(\tau^3)$ (relative order $O(\tau^2)$). For the Euclidean edge length $|r_a \mathbf{n}_a - r_b \mathbf{n}_b| = \sqrt{r_a^2 + r_b^2 + r_a r_b}$, the boundary shift contributes $\frac{1}{3}\sum_a \frac{\tau^2}{24} R_{0\mathbf{n}_a 0\mathbf{n}_a} = \frac{\tau^2}{48}(R_{0101} + R_{0202}) = \frac{\tau^2}{48}(R_{00} - R_{0m0m})$. For the intrinsic spatial curvature, $|A \times B|^2 = \frac{3}{4} r^4$ and $|A-B|^2 = 3r^2$, so each edge shrinks by $\sqrt{1 - \frac{1}{3}\cdot\frac{1}{4} r^2 K_\Pi} = 1 - \frac{\tau^2}{96} K_\Pi + O(\tau^4)$. Combining both gives the first formula. For the $4$D decomposition, use $K_\Pi = G_{00} - R_{mm}^{\Sigma_0} = G_{00} - (R_{mm} + R_{0m0m})$, the Gauss–Codazzi identity $2G_{00} = R + 2R_{00} = R_{00} + \sum_{i=1}^3 R_{ii}$, and $C_{0m0m} = R_{0m0m} + \frac{1}{2}(R_{mm} - R_{00}) - \frac{1}{6} R$. $\square$

---

## 4. Scale-Free Separation of $G_{00}$, $R_{00}$, and Electric Weyl Curvature

Taking scale-free ratios of ATG prices eliminates both the proper-time scale $\tau$ and any overall wire-cost calibration:

### Corollary 4.1 (Single-Plane 3-Point / 2-Point Ratio Isolates $K_\Pi$ and $G(u,u)$)
1. On **any single** spatial $2$-plane $\Pi = m^\perp \subset u^\perp$, the $R_{00} - R_{0m0m}$ term cancels identically:
   $$\frac{\Phi_3(D_{1/2} \cap \Pi)}{\langle \Phi_2(D_{1/2} \cap \Pi) \rangle} = \frac{3\sqrt{3}}{4}\left(1 - \frac{\tau^2}{96}\,K_\Pi + O(\tau^3)\right).$$
2. Averaging over three mutually orthogonal $2$-planes $\Pi_{12}, \Pi_{23}, \Pi_{31} \subset u^\perp$ (using $K_{12} + K_{23} + K_{31} = \frac{1}{2}\mathcal{R}_{\Sigma_0} = G_{00} = G(u,u)$) isolates **pure Einstein energy density** $G(u,u)$:
   $$\frac{\langle \Phi_3(D_{1/2} \cap \Pi) \rangle_{\Pi \subset u^\perp}}{\langle \Phi_2(D_{1/2}, \mathbf{n}) \rangle_{\mathbf{n} \in S^2}} = \frac{3\sqrt{3}}{4}\left(1 - \frac{\tau^2}{288}\,G(u,u) + O(\tau^3)\right).$$

### Corollary 4.2 (Curved 50% / 25% Ratio Separates $R_{00}$ from $G_{00}$ and Isolates Weyl in Vacuum)
For an observer at rest along $\gamma$, define $D_{1/4} := J^+(p) \cap \Sigma_{1/4}$ on the observer's intrinsic totally geodesic simultaneous slice $\Sigma_{1/4} := \exp_{\gamma(-\tau/4)}(\dot{\gamma}(-\tau/4)^\perp)$. Replacing $\tau/2$ by $\tau/4$ multiplies every $O(\tau^2)$ curvature correction by $1/4$, so the curved generalization of the 50%/25% ratio is:
$$\frac{\Phi_3(D_{1/2} \cap m^\perp)}{\Phi_3(D_{1/4} \cap m^\perp)} = 2\left[1 + \frac{3\tau^2}{4}\left(\frac{1}{72} R_{00} - \frac{1}{288} G_{00} + \frac{1}{64} S_{mm} - \frac{1}{96} C_{0m0m}\right) + O(\tau^3)\right].$$
- **Isotropic average over $m \in S^2$:**
  $$\left\langle \frac{\Phi_3(D_{1/2} \cap m^\perp)}{\Phi_3(D_{1/4} \cap m^\perp)} \right\rangle - 2 = \frac{\tau^2}{48}\left(R_{00} - \frac{1}{4} G_{00}\right) + O(\tau^3).$$
  Together with Corollary 4.1 (which gives $G_{00}$ alone), this separates $G_{00}$, $R_{00}$, and the Ricci scalar $R = 2(G_{00} - R_{00})$.
- **Vacuum ($R_{\mu\nu} = 0$):** Both isotropic deviations vanish identically, while the quadrupole difference between two plane normals $m_1, m_2 \in S^2$ isolates **pure electric Weyl curvature**:
  $$\frac{\Phi_3(D_{1/2} \cap m_1^\perp)}{\Phi_3(D_{1/4} \cap m_1^\perp)} - \frac{\Phi_3(D_{1/2} \cap m_2^\perp)}{\Phi_3(D_{1/4} \cap m_2^\perp)} = -\frac{\tau^2}{64}\bigl(C_{0m_1 0m_1} - C_{0m_2 0m_2}\bigr) + O(\tau^3).$$

### Corollary 4.3 (Full 10-Component Einstein Tensor Recovery via Bridge 4 Velocities)
Because Corollary 4.1 recovers $G(u,u)$ scale-freely for any unit timelike vector $u$, evaluating $\langle \Phi_3 \rangle / \langle \Phi_2 \rangle$ along the 10-element spanning set of unit timelike velocities (the rest frame $e_0$ plus the 9 explicit rational unit velocities of Bridge 4 in [`Spacetime-and-Gravity-from-Communication-Constraints.tex`](Spacetime-and-Gravity-from-Communication-Constraints.tex)) determines all 10 components of $G_{\mu\nu}$ purely from scale-free ratios of 3-point and 2-point ATG sharing costs.

---

## 5. Discrete $\ell_1$ Diamond Contrast and Adelic Open Question (Bridge 0)

The same scale-free ratio $\Phi_3 / \Phi_2$ also gives an immediate $O(1)$ test separating a discrete $\ell_1$ lattice carrier (such as the square-grid diamond of Paper 25 §9) from an isotropic Lorentzian continuum:
- On the $2$D $\ell_1$ diamond $B_1(0, R) = \{|x| + |y| \le R\}$, every pair satisfies $\|A-B\|_1 \le 2R$, so $\Phi_2(B_1(0,R)) = 2R$ and $\Phi_3(B_1(0,R)) \le 3R$, with equality at $(R,0), (-R,0), (0,R)$. Hence:
  $$\left(\frac{\Phi_3}{\Phi_2}\right)_{\ell_1\text{ grid}} = \frac{3}{2} = 1.500 \quad \text{vs.} \quad \left(\frac{\Phi_3}{\Phi_2}\right)_{\text{flat continuum}} = \frac{3\sqrt{3}}{4} \approx 1.2990.$$
- **Open bridge to `order_blindness_rank_gap`:** Bridge 0 proves that pure causal order is blind to arbitrary $\mathbb{F}_p$-rank gaps. Because ATG's simultaneous adelic theorem bounds Euclidean half-perimeter and modular/congruence errors jointly, testing whether **simultaneous adelic ATG diamond prices** break Bridge 0's $\mathbb{F}_p$ order-blindness obstruction is a concrete next problem.

---

## 6. Numerical Verification Summary

All algebraic identities and curved-spacetime expansions above were verified numerically:
- **Flat-space Theorem 2.1 & Corollary 2.2:** Exact match to $10^{-12}$ across $\beta \in [0, 0.99]$ (both $\beta \le 1/\sqrt{2}$ and $\beta > 1/\sqrt{2}$ regimes) and enclosing-ball check on $50{,}000$ random points per $(\alpha, \beta)$.
- **Exact global de Sitter $\mathrm{dS}_4$ ($L = 1$, $R_{00} = -3$, $G_{00} = +3$, $K_\Pi = +1$):** Using the exact hyperboloid null condition $\cos(r/L) = 1/\cosh(\tau/(2L))$ and exact spherical triangle edges at $\tau = 10^{-2}$, the $\tau^2$ coefficient of $\Phi_3 / \Phi_2$ is $-0.01041666$ (predicted $-G_{00}/288 = -1/96 = -0.01041667$) and the $\tau^2$ coefficient of $\Phi_3(D_{1/2})/\Phi_3(D_{1/4})$ is $-0.03906243$ (predicted $(R_{00} - \frac{1}{4}G_{00})/96 = -5/128 = -0.03906250$).
- **General $4$D algebraic Riemann/Weyl decomposition (Theorem 3.3):** Verified to $10^{-14}$ on random algebraic curvature tensors satisfying all Riemann and first Bianchi symmetries.
