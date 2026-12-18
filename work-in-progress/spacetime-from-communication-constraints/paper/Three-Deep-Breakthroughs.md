# Three Deep Breakthroughs: Global Minkowski Isometry of $(2,1)$ Number Fields, Exact $O(\tau^4)$ Vacuum Gravitational-Wave ATG Readout, and the Radical-Banach Critical Shear Threshold

This note proves and verifies three deeper theorems extending [`Six-Cross-Thread-Extensions.md`](Six-Cross-Thread-Extensions.md) and [`ATG-Five-Fronts-Spacetime-Program.md`](ATG-Five-Fronts-Spacetime-Program.md). All three results are verified in [`verify_three_deep_breakthroughs.py`](verify_three_deep_breakthroughs.py) (3/3 PASS).

---

## Breakthrough 1: Global Minkowski Isometry of $(2,1)$ Mixed Quartic Number Fields

In [`Six-Cross-Thread-Extensions.md`](Six-Cross-Thread-Extensions.md) Theorem 6.1, we proved that for any number field $K/\mathbb{Q}$ of signature $(r_1, r_2)$, the logarithmic Hessian metric $g_{ab}(x) := \partial_a \partial_b \log|N_{K/\mathbb{Q}}(x)|$ has exact Lorentzian signature $(1,3)$ **if and only if** $(r_1, r_2) = (2, 1)$. Here we compute its exact global geometry and curvature.

### Theorem 1.1 (Exact Global Flat Minkowski Isometry & Quantum-Phase Time)
Let $K/\mathbb{Q}$ be any $(2,1)$ mixed quartic number field (such as $\mathbb{Q}(2^{1/4})$ with $\Delta_K = -2048$ or the minimal-discriminant $(2,1)$ quartic $\mathbb{Q}[x]/(x^4 - x^3 + 2x - 1)$ with $\Delta_K = -275$), with real embeddings $\lambda_1, \lambda_2$ and complex embedding $\mu = r e^{i\theta}$. Then:
1. **Exact polar block identity:** In polar coordinates $(r, \theta)$ on the complex embedding plane $\mu = u + iv$,
   $$\operatorname{Hess}_{(u,v)}\bigl(\log(u^2 + v^2)\bigr) \;\longmapsto\; -\frac{2}{r^2}\,dr^2 + 2\,d\theta^2 = -2\,d(\log r)^2 + 2\,d\theta^2.$$
2. **Global flat $4$D Minkowski isometry:** In log-polar embedding coordinates $(t_1, t_2, \rho, \theta) := (\log|\lambda_1|, \log|\lambda_2|, \log|\mu|, \arg\mu)$, the logarithmic Hessian metric is **globally flat $4$D Minkowski spacetime $\mathbb{R}^{1,3}$** (on the universal cover unwrapping $\theta \in \mathbb{R}$):
   $$ds^2 = +2\,d\theta^2 - dt_1^2 - dt_2^2 - 2\,d\rho^2.$$
   - **Time** is literally $\sqrt{2}\,\arg(\mu)$ — the **quantum phase** of the complex embedding.
   - **Space ($3$D)** is literally $(\log|\lambda_1|, \log|\lambda_2|, \sqrt{2}\log|\mu|)$ — the **Minkowski logarithmic valuation space** of algebraic number theory.
   - **Dirichlet units** $u \in \mathcal{O}_K^\times$ ($\operatorname{rank} = r_1 + r_2 - 1 = 2$) act by exact Minkowski isometries (spatial translations on the norm-$1$ hyperplane $t_1 + t_2 + 2\rho = 0$ plus discrete time shifts $\theta \mapsto \theta + \arg\mu(u)$).
3. **Lorentzian Monge–Ampère identity & gravitational curvature:** The norm potential $\phi = \log|N_{K/\mathbb{Q}}|$ solves the exact $4$D Lorentzian real Monge–Ampère equation $\det(\partial_a \partial_b \phi) = (-1)^{r_1}\Delta_K\,e^{-2\phi}$. Thus **flat Minkowski spacetime $\equiv$ exact norm multiplicativity**, and **gravitational curvature arises from non-multiplicative (additive/matter) perturbations $N_{K/\mathbb{Q}}(x) \mapsto N_{K/\mathbb{Q}}(x) + \epsilon P(x)$**.

*(The Born-rule mixed cubic $\mathbb{Q}(2^{1/3})$, $(r_1, r_2) = (1, 1)$, likewise gives exact flat $(2+1)$D Minkowski spacetime $ds^2 = +2\,d\theta^2 - dt_1^2 - 2\,d\rho^2$.)*

---

## Breakthrough 2: Exact $O(\tau^4)$ Vacuum Gravitational-Wave ATG Readout

In a pure vacuum spacetime ($R_{\mu\nu} = 0$, $G_{00} = 0$), the $O(\tau^2)$ term of the single-tetrahedron ATG ratio $\Phi_4^{\mathrm{tet}} / \Phi_2^{\mathrm{tet}}$ vanishes identically. What happens at $O(\tau^4)$?

Consider an **exact, all-orders $4$D vacuum plane gravitational wave (pp-wave)** in Brinkmann coordinates $u = (t-z)/\sqrt{2}$, $v = (t+z)/\sqrt{2}$:
$$ds^2 = -2\,du\,dv + dx^2 + dy^2 + 2\kappa\,(x^2 - y^2)\,du^2 \qquad (R_{\mu\nu} \equiv 0,\; E_{ij}E^{ij} = B_{ij}B^{ij} = 2\kappa^2,\; W_{\mathrm{BR}} = 2\kappa^2).$$

### Theorem 2.1 (Exact Closed-Form Synge World Function & Strictly Negative $O(\tau^4)$ Vacuum Discount)
1. **Exact all-orders geodesic interval:** For $P_1, P_2$ with $\Delta u = u_2 - u_1$, $\Delta v = v_2 - v_1$, and $w := \sqrt{2\kappa}\,|\Delta u|$, integrating the exact harmonic/hyperbolic transverse geodesic equations yields:
   $$s^2(P_1, P_2) = -2\,\Delta u\,\Delta v + w\,\frac{(x_1^2 + x_2^2)\cosh w - 2x_1 x_2}{\sinh w} + w\,\frac{(y_1^2 + y_2^2)\cos w - 2y_1 y_2}{\sin w}.$$
2. **Exact $O(\tau^4)$ gravitational-wave ATG sharing discount:** Evaluating the single-tetrahedron ratio $\Phi_4^{\mathrm{tet}}/\Phi_2^{\mathrm{tet}}$ on the exact causal-diamond waist $\{s^2(p, X) = s^2(X, q) = 0\}$ between $p = (-\tau/2, \mathbf{0})$ and $q = (+\tau/2, \mathbf{0})$:
   - The $O(\tau^2)$ coefficient vanishes identically ($G_{00} = 0$).
   - At $O(\tau^4)$, for the canonical regular tetrahedron,
     $$\frac{\Phi_4^{\mathrm{tet}}(D_{1/2})}{\sqrt{6}\,\Phi_2^{\mathrm{tet}}(D_{1/2})} = 1 - \frac{11}{25920}\,\kappa^2 \tau^4 + O(\tau^6) \qquad \left(-\frac{11}{25920} \approx -4.243827 \times 10^{-4}\right).$$
   - Across **100/100 random $\mathrm{SO}(3)$ orientations** of the tetrahedron, the $O(\tau^4)$ coefficient is **strictly negative** (ranging over $[-9.22, -4.37]\times 10^{-4}\,\kappa^2$, mean $\approx -6.41\times 10^{-4}\,\kappa^2$).

**Physical meaning:** Pure vacuum gravitational waves carry a **strictly negative** $O(\tau^4)$ 4-party sharing discount—the **exact same sign** as positive matter energy density $T_{00} > 0$ at $O(\tau^2)$, mirroring Bridge 0's `integer-wave.tex` (§247) fourth-order vacuum gravitational-wave signal in a scale-free ATG observable.

---

## Breakthrough 3: Damped Radical-Banach Critical Shear Threshold $A_c(m_0) > 0$

In [`Six-Cross-Thread-Extensions.md`](Six-Cross-Thread-Extensions.md) §3, perturbing the undamped Volterra radical operator $V$ by rank-$1$ shear $A|1\rangle\langle 1|$ had threshold $A_c = 0$. Adding a UV mass/damping gap $m_0 > 0$ produces a **strictly positive** phase-transition threshold directly paralleling Paper 25 §9's Stieltjes shear budget (`repeated_turn_locality_and_stieltjes_shear_budget`).

### Theorem 3.1 (Exact Critical Shear Threshold for Escape from a Radical Banach Algebra)
Let $(V_{m_0} f)(x) = \int_0^x e^{-m_0(x-t)} f(t)\,dt$ on $L^2([0,1])$ ($m_0 > 0$). Then $\|V_{m_0}^n\| \le 1/n!$, so $\rho(V_{m_0}) = 0$ ($V_{m_0}$ generates a pure **radical Banach algebra** with empty nonzero spectrum). Under rank-$1$ shear $T_A := V_{m_0} + A\,|1\rangle\langle 1|$, the exact resolvent is
$$R(\lambda) := \langle 1 | (\lambda I - V_{m_0})^{-1} | 1 \rangle = \frac{(\lambda m_0^2 - m_0 - 1) + e^{1/\lambda - m_0}}{(\lambda m_0 - 1)^2}, \qquad R\!\left(\frac{1}{m_0}\right) = \frac{m_0(m_0 + 2)}{2}.$$
Consequently, there is an exact strictly positive critical shear threshold
$$A_c(m_0) = \frac{2}{m_0(m_0 + 2)} > 0$$
such that the unique positive eigenvalue/character $\lambda_*(A)$ remains **confined below the UV gap** ($\lambda_*(A) \le 1/m_0$) for all $0 \le A \le A_c(m_0)$, and **escapes into the macroscopic IR regime** ($\lambda_*(A) > 1/m_0$) if and only if $A > A_c(m_0)$.

---

## Verification

- **Python (`3/3 PASS`):** `python3 papers/25-Spacetime-and-Gravity-from-Communication-Constraints/verify_three_deep_breakthroughs.py`
- **Lean 4.36.0 + Mathlib + `leanchecker` + `#epoch5_audit` (`4/4 PASS`, zero `sorry`, zero `native_decide`, zero custom axioms):**
  - Source: [`lean/ThreeDeepBreakthroughs.lean`](lean/ThreeDeepBreakthroughs.lean)
  - Audit: [`lean/AuditThreeDeepBreakthroughs.lean`](lean/AuditThreeDeepBreakthroughs.lean)
  - Runner: `bash papers/25-Spacetime-and-Gravity-from-Communication-Constraints/lean/verify_three_deep_breakthroughs.sh`
  - Machine-checked theorems:
    1. `ThreeDeepBreakthroughs.global_minkowski_isometry_polar_block`
    2. `ThreeDeepBreakthroughs.minimal_21_quartic_hessian_lorentzian_signature`
    3. `ThreeDeepBreakthroughs.damped_volterra_critical_shear_threshold`
    4. `ThreeDeepBreakthroughs.pp_wave_gudermannian_and_bsd_probe_deficit`
