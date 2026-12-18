# Adelic Monge–Ampère Unification: One $S_4$ $(2,1)$-Quartic Field for Paper 25, Non-Multiplicative Curvature, and the Scalar-Hessian Spin-2 Rigidity Theorem

This note develops and verifies nine theorems attacking the Synthesis Wall, Matter–Gravity Coupling Wall, Nonlinear Vacuum & Colliding-Wave Graviton Wall, and Exact Arithmetic/PID Anatomy of [`Spacetime-and-Gravity-from-Communication-Constraints.tex`](Spacetime-and-Gravity-from-Communication-Constraints.tex) (Paper 25), verified in Python ([`verify_adelic_monge_ampere.py`](verify_adelic_monge_ampere.py), 9/9 PASS) and Lean 4.36.0 ([`lean/AdelicMongeAmpereUnification.lean`](lean/AdelicMongeAmpereUnification.lean), 9/9 PASS).

---

## Theorem 1: One Single $S_4$ $(2,1)$-Quartic Field Unifies the Entire Algebraic Ladder of Paper 25

Consider the four-term monic quartic polynomial:
$$f_*(x) = x^4 + 6x^2 + 8x - 3, \qquad K_* := \mathbb{Q}[x]/(f_*).$$

1. **Irreducibility & signature $(2,1)$:** $f_*(x) \equiv x^4 + x^2 + 3x + 2 \pmod 5$ has no root and no monic quadratic factor in $\mathbb{F}_5[x]$, hence $f_*$ is irreducible over $\mathbb{Q}$. Its discriminant is strictly negative,
   $$\Delta(f_*) = -442368 = -108 \cdot 64^2 = -3 \cdot 384^2 < 0,$$
   forcing exact signature $(r_1, r_2) = (2, 1)$.
2. **Global flat $4$D Minkowski spacetime $\mathbb{R}^{1,3}$:** By [`Three-Deep-Breakthroughs.md`](Three-Deep-Breakthroughs.md) Theorem 1.1, $\operatorname{Hess}(\log|N_{K_*/\mathbb{Q}}|)$ is globally isometric to exact flat $4$D Minkowski space $ds^2 = +2\,d\theta^2 - dt_1^2 - dt_2^2 - 2\,d\rho^2$ (with quantum phase $\sqrt{2}\arg(\mu)$ as time). At the identity $(1,0,0,0)$, $H_* = \operatorname{Hess}(\log N_{K_*})|_{\mathrm{id}}$ derives directly from $2Q(x) - L(x)^2$ and admits the **all-integer** unit lower-triangular congruence:
   $$H_* = L_*\operatorname{diag}(-4, +12, -96, -96)L_*^T, \qquad L_* = \begin{pmatrix} 1 & 0 & 0 & 0 \\ 0 & 1 & 0 & 0 \\ -3 & 2 & 1 & 0 \\ -6 & -7 & 0 & 1 \end{pmatrix}, \qquad \det H_* = -442368,$$
   certifying exact $(1+, 3-)$ four-dimensional Lorentzian signature.
3. **Exact Born-rule cubic resolvent $\mathbb{Q}(2^{1/3})$:** The Ferrari cubic resolvent of $f_*$ is
   $$g(y) = y^3 - 6y^2 + 12y - 136 = (y - 2)^3 - 2 \cdot 4^3,$$
   whose real root $y_0 = 2 + 4\cdot 2^{1/3}$ generates the **exact Born-rule cubic field $\mathbb{Q}(2^{1/3})$** ($a^3 + 2b^3 + 4c^3 - 6abc$, $\Delta = -108$).
4. **Exact Eisenstein quadratic subfield $\mathbb{Q}(\sqrt{-3})$ & $S_4$ tetrahedral Galois group:** Since $\Delta(f_*) = -3 \cdot 384^2$ is non-square and $g(y)$ is irreducible over $\mathbb{Q}$, $\operatorname{Gal}(\widetilde{K_*}/\mathbb{Q}) \cong S_4$ (**Bridge 1's $S_4$-isotropy** of the 4-port tetrahedral junction) with unique quadratic subfield $\mathbb{Q}(\sqrt{\Delta(f_*)}) = \mathbb{Q}(\sqrt{-3})$ (**Bridge 0's $\det G = -3$** and **Paper 25 §8's 3-generation Standard Model base field $F_0$**):
   $$\mathbb{Q} \;\subset\; \underbrace{\mathbb{Q}(\sqrt{-3})}_{\substack{\text{Bridge 0 }(\det G=-3)\\ \text{SM }3\text{-gen }F_0}} \;\subset\; \underbrace{\mathbb{Q}(2^{1/3}, \sqrt{-3})}_{\substack{\text{Born-rule cubic}\\ \text{splitting field }(S_3)}} \;\subset\; \underbrace{\widetilde{K_*}}_{\substack{\text{Bridge 1 }S_4\\ \text{4-port tetrahedron}}} \;\supset\; \underbrace{K_* = \mathbb{Q}[x]/(x^4 + 6x^2 + 8x - 3)}_{\substack{(2,1)\text{ quartic }\implies\\ \text{exact global 4D }\mathbb{R}^{1,3}\text{ Minkowski}}}.$$

---

## Theorem 2: Non-Multiplicative Perturbations, Automatic Volume Preservation & Conformal Einstein Curvature

Perturbing the norm form $N_{K_*}(x) \mapsto N_{K_*}(x)\bigl(1 + \epsilon\,\psi(x)\bigr)$ shifts the flat Minkowski metric $\eta = \operatorname{diag}(+1,-1,-1,-1)$ (in log-polar coordinates $X = (\sqrt{2}\theta, \log|\lambda_1|, \log|\lambda_2|, \sqrt{2}\log|\mu|)$) by pure diffeomorphism gauge $\partial_A\partial_B\psi$ plus the exact physical metric perturbation:
$$h^{\mathrm{phys}}_{AB} = \begin{pmatrix} +\frac{\sqrt{2}}{2}\partial_3\psi & 0 & 0 & -\frac{\sqrt{2}}{2}\partial_0\psi \\ 0 & -\partial_1\psi & 0 & 0 \\ 0 & 0 & -\partial_2\psi & 0 \\ -\frac{\sqrt{2}}{2}\partial_0\psi & 0 & 0 & -\frac{\sqrt{2}}{2}\partial_3\psi \end{pmatrix}.$$

1. **Trace = Euler homogeneity operator (automatic Bridge 3 volume preservation):**
   $$\operatorname{Tr}_\eta(h^{\mathrm{phys}}) = \bigl(\partial_1 + \partial_2 + \sqrt{2}\,\partial_3\bigr)\psi = (x \cdot \nabla_x)\psi.$$
   Consequently, **every homogeneous degree-$4$ polynomial perturbation** $N_\epsilon(x) = N_{K_*}(x) + \epsilon P(x)$ ($\deg P = 4 \implies \deg\psi = 0$) automatically satisfies $\operatorname{Tr}_\eta(h^{\mathrm{phys}}) \equiv 0$ (exact volume preservation) and linearizes the Lorentzian Monge–Ampère equation $\det(\operatorname{Hess}\phi_\epsilon) = \Delta_{K_*} e^{-2\phi_\epsilon}$ to the exact $4$D Klein–Gordon equation $\Box_{\mathrm{Mink}}\psi + 2\psi = 0$.
2. **Exact contracted Bianchi identity:** $\partial^A G^{(1)}_{AB}[\psi] \equiv 0$ identically for all $\psi$.
3. **Explicit curved conformal/radiation Einstein tensor:** For the degree-$0$ homogeneous quartic perturbation $P = \lambda_1^2 \lambda_2^2$ ($\psi = \lambda_1\lambda_2/|\mu|^2 = e^{X_1 + X_2 - \sqrt{2}X_3}$), $\operatorname{Tr}_\eta(h^{\mathrm{phys}}) \equiv 0$, $R^{(1)} \equiv 0$, there are **72 nonzero Riemann components**, and the exact linearized Einstein tensor is a conserved, traceless radiation-like stress tensor:
   $$G^{(1)}_{AB} = \psi\begin{pmatrix}-2 & 0 & 0 & 0 \\ 0 & -1 & 1 & 0 \\ 0 & 1 & -1 & 0 \\ 0 & 0 & 0 & 0\end{pmatrix}, \qquad \operatorname{Tr}_\eta(G^{(1)}) \equiv 0.$$

---

## Theorem 3: Scalar-Hessian Vacuum Rigidity / Pure-Gauge Dichotomy (Why Vacuum Spin-2 Gravitons Require Non-Hessian Deformations)

**Theorem (Exhaustive Classification over $\mathbb{C}^4$).** For **every** wavevector $k \in \mathbb{C}^4$ of an exponential scalar perturbation $\psi = e^{k\cdot X}$ of $\phi_0 = \log|N_{K_*}|$:
$$\forall B, D,\;\mathrm{Ric}^{(1)}_{BD}(k) = 0 \quad \Longleftrightarrow \quad \exists v \in \mathbb{C}^4,\; h^{\mathrm{phys}}_{AB}(k) = k_A v_B + k_B v_A \quad \Longrightarrow \quad \forall A,B,C,D,\;\mathrm{Riem}^{(1)}_{ABCD}(k) = 0.$$

Every vacuum solution across all 13 algebraic branches of $\mathrm{Ric}^{(1)}(k) = 0$ is an **exact pure linearized diffeomorphism** with zero Weyl curvature. **Physical meaning:** scalar non-multiplicative norm perturbations generate strictly matter-coupled (Ricci-curved) gravity; propagating vacuum spin-$2$ Weyl gravitons strictly require breaking Hessian integrability ($\partial_c g_{ab} = \partial_a g_{cb}$) by adding non-Hessian transverse-traceless tensor modes $g_{ab} = \partial_a\partial_b\phi + h^{\mathrm{TT}}_{ab}$.

---

## Theorem 4: Adelic Product-Formula Spacetime Volume Law ($\infty \leftrightarrow p$ with Zero Free Parameter)

Combining the exact $4$D Lorentzian Monge–Ampère determinant $|\det g_\infty(\alpha)| = |\Delta_{K_*}| / |N_{K_*}(\alpha)|_\infty^2$ with the Artin–Whaples product formula $|N(\alpha)|_\infty \prod_p |N(\alpha)|_p = 1$ on $K_*^\times$:
$$\sqrt{\bigl|\det g_\infty(\alpha)\bigr|} = \sqrt{|\Delta_{K_*}|}\,\prod_{p\text{ prime}} \bigl|N_{K_*}(\alpha)\bigr|_p = \sqrt{|\Delta_{K_*}|}\,\prod_{p\text{ prime}} p^{-v_p(N_{K_*}(\alpha))}.$$
Increasing any finite prime valuation $v_{p_0}(N_{K_*}(\alpha)) \mapsto v_{p_0} + 1$ deterministically rescales the archimedean $4$D Lorentzian spacetime volume element $\sqrt{|\det g_\infty|}$ by $p_0^{-1}$ with **zero free coupling constant**.

---

## Theorem 5: Non-Hessian $\mathrm{SL}_2(\mathbb{R})$ Shear on the $r_1 = 2$ Real Embeddings = Exact 2-Polarization Vacuum Spin-2 Weyl Gravitons

By Theorem 3, propagating vacuum spin-$2$ gravitons must break Hessian integrability ($\partial_c h_{ab} = \partial_a h_{cb}$). On the $(2,1)$ quartic field $K_*$, the exact geometric source of the two graviton polarizations ($+$ and $\times$) is canonical:
- The **$r_2 = 1$ complex embedding** $\mu = r e^{i\theta}$ supplies the propagation light-cone $(X^0, X^3) = (\sqrt{2}\theta, \sqrt{2}\log r)$ with null wavevector $k = (\omega, 0, 0, \omega)$.
- The **$r_1 = 2$ real embeddings** $(\lambda_1, \lambda_2)$ supply the $2$D transverse plane $(X^1, X^2) = (\log|\lambda_1|, \log|\lambda_2|)$, whose norm-preserving ($\det = 1$) symmetric deformations are the $2$-dimensional traceless symmetric Lie-algebra space $\mathrm{Sym}^2_0(\mathbb{R}^2) \subset \mathfrak{sl}_2(\mathbb{R})$:
  $$h^{\mathrm{TT}}(A_+, A_\times) = \begin{pmatrix} 0 & 0 & 0 & 0 \\ 0 & A_+ & A_\times & 0 \\ 0 & A_\times & -A_+ & 0 \\ 0 & 0 & 0 & 0 \end{pmatrix}.$$

**Theorem (`non_hessian_sl2_shear_vacuum_spin2_gravitons`).** For every $\omega, A_+, A_\times \in \mathbb{R}$ at $k = (\omega, 0, 0, \omega)$:
1. **Exact tracelessness & transversality:** $\operatorname{Tr}_\eta(h^{\mathrm{TT}}) = 0$ and $\sum_A \eta^{AA} k_A h^{\mathrm{TT}}_{AB} = 0$.
2. **Exact $4$D vacuum Einstein solution:** $\mathrm{Ric}^{(1)}_{BD}(k, h^{\mathrm{TT}}) \equiv 0$ for all $B, D$.
3. **Exact vacuum Weyl curvature & positive Bel–Robinson superenergy:**
   $$C^{(1)}_{0101} = -\frac{\omega^2 A_+}{2}, \qquad C^{(1)}_{0202} = +\frac{\omega^2 A_+}{2}, \qquad C^{(1)}_{0102} = -\frac{\omega^2 A_\times}{2},$$
   $$(C^{(1)}_{0101})^2 + (C^{(1)}_{0202})^2 + 2(C^{(1)}_{0102})^2 = \frac{\omega^4(A_+^2 + A_\times^2)}{2} > 0 \quad (\omega \neq 0,\; (A_+, A_\times) \neq (0,0)).$$
4. **Exact Hessian non-integrability identity:** Defining the Codazzi/Hessian obstruction tensor $T_{CAB}(k, h) := k_C h_{AB} - k_A h_{CB}$ (which vanishes identically for every scalar Hessian perturbation), we have $T_{011} = \omega A_+$, $T_{012} = \omega A_\times$, and
   $$C^{(1)}_{0101} = -\frac{\omega}{2}\,T_{011}, \qquad C^{(1)}_{0102} = -\frac{\omega}{2}\,T_{012}.$$
5. **Exact linearized superposition:** $\mathrm{Ric}^{(1)}(k, h^{\mathrm{phys}} + h^{\mathrm{TT}}) = \mathrm{Ric}^{(1)}(k, h^{\mathrm{phys}})$—so scalar non-multiplicative norm perturbations supply the matter-coupled Ricci sector while non-Hessian $\mathrm{SL}_2(\mathbb{R})$ shears on the $r_1 = 2$ real embeddings supply the exact 2-polarization vacuum spin-2 graviton sector with zero interference.

---

## Theorem 6: All-Orders Nonlinear $\mathrm{SL}_2(\mathbb{R})$ Vacuum Einstein Focusing & Poincaré $\mathbb{H}^2$ Raychaudhuri Law

Extending Theorem 5 from linearized $+,\times$ waves to full **all-orders nonlinear general relativity**, consider the exact Baldwin–Jeffery–Rosen metric on the $(2,1)$ spacetime $K_* \otimes \mathbb{R}$:
$$ds^2 = du\,dv - \gamma_{ij}(u)\,dX^i dX^j, \qquad \gamma(u) = L(u)^2 M(u),$$
where $u = X^0 - X^3$ is the $r_2 = 1$ complex null coordinate, $L(u) > 0$ is the transverse area-radius, and $M(u) \in \mathrm{SL}_2(\mathbb{R})/\mathrm{SO}(2)$ acts on the $r_1 = 2$ real embeddings $(X^1, X^2)$ in Poincaré upper-half-plane coordinates $z(u) = x(u) + i y(u) \in \mathbb{H}^2$ ($y(u) > 0$):
$$M(x, y) = \begin{pmatrix} 1/y & x/y \\ x/y & (x^2 + y^2)/y \end{pmatrix}, \qquad \det M = 1.$$

**Theorem (`nonlinear_sl2_poincare_h2_raychaudhuri_focusing`).** For arbitrary non-commuting smooth nonlinear waves $(L(u), x(u), y(u))$ with $L > 0, y > 0$:
1. **Exact Poincaré $\mathbb{H}^2$ shear-energy identity:**
   $$\sigma_{ij}\sigma^{ij} := \frac{1}{4}\operatorname{Tr}\bigl((M^{-1}M')^2\bigr) = \frac{1}{2}\,\frac{x'(u)^2 + y'(u)^2}{y(u)^2} \ge 0.$$
2. **Exact all-orders nonlinear Ricci & 4D null Raychaudhuri identity:** With null expansion $\theta(u) := 2 L'(u)/L(u)$ ($\theta' = 2 L''/L - \theta^2/2$):
   $$R_{uu} := -\frac{1}{2}\operatorname{Tr}(\gamma^{-1}\gamma'') + \frac{1}{4}\operatorname{Tr}\bigl((\gamma^{-1}\gamma')^2\bigr) = -2\frac{L''(u)}{L(u)} - \frac{1}{2}\,\frac{x'(u)^2 + y'(u)^2}{y(u)^2} = -\bigl(\theta' + \tfrac{1}{2}\theta^2 + \sigma_{ij}\sigma^{ij}\bigr).$$
3. **Exact vacuum focusing equivalence & Hawking–Penrose caustic rate:**
   $$R_{uu} = 0 \;\Longleftrightarrow\; L''(u) + \frac{1}{4}\,\frac{x'(u)^2 + y'(u)^2}{y(u)^2}\,L(u) = 0,$$
   connecting all-orders nonlinear $\mathrm{SL}_2(\mathbb{R})$ waves directly to Bridge 2's Sturm–Wronskian focusing ODE (`weyl_shear_wronskian_monotonicity`), forcing $L'' \le 0$ everywhere, strict focusing $L'' < 0$ whenever $(x', y') \neq (0,0)$, and $\frac{d}{du}(1/\theta) = \frac{1}{2} + \sigma^2/\theta^2 \ge \frac{1}{2}$ whenever $\theta \neq 0$.
4. **Exact $\mathrm{GL}_2^+(\mathbb{R})/\mathrm{SL}_2(\mathbb{R})/\mathrm{SL}_2(\mathbb{Z})$ Möbius invariance:** Under $z \mapsto \frac{az+b}{cz+d}$ ($ad-bc \neq 0$), the Poincaré $\mathbb{H}^2$ kinetic energy $(x'^2+y'^2)/y^2$ is strictly invariant, linking nonlinear gravitational-wave moduli directly to the $\mathrm{SL}_2(\mathbb{Z})$ instanton/modular sector of Frontier F4.

---

## Theorem 7: Exact Maximal Order $\mathcal{O}_{K_*}$, Prime Splitting Spectrum, and Rank-2 Minkowski Unit Lattice of $K_*$

**Theorem (`unifying_quartic_maximal_order_prime_splitting_and_rank2_units`).** For $K_* = \mathbb{Q}[x]/(f_*)$ with $f_*(x) = x^4 + 6x^2 + 8x - 3$:
1. **Exact splitting identity & prime spectrum:**
   $$f_*(x) = (x+1)^4 - 4(1 - x + x^3),$$
   yielding exact factorizations at $p = 2$ ($(x+1)^4$, totally ramified binary carry prime), $p = 3$ ($x(x-1)^3$, exact $1+3$ ramified split at the Eisenstein cubic prime), $p = 7$ ($(x+2)(x^3 - 2x^2 + 3x + 2)$ with irreducible cubic over $\mathbb{F}_7$), and $p = 11$ (inert degree $4$, irreducible over $\mathbb{F}_{11}$).
2. **Exact maximal order $\mathcal{O}_{K_*}$ & field discriminant $\Delta_{K_*} = -6912 = -2^8 \cdot 3^3$:** The index-$8$ order
   $$\mathcal{O}_{K_*} = \mathbb{Z} \oplus \mathbb{Z}\alpha \oplus \mathbb{Z}\frac{(\alpha+1)^2}{2} \oplus \mathbb{Z}\frac{\alpha^3+\alpha^2+\alpha+1}{4}$$
   is closed under multiplication (certified via exact cleared-denominator integer matrix similarities in $M_4(\mathbb{Z})$), admits zero $2$- or $3$-enlargements (exhaustively checked in Python), and has exact trace Gram determinant
   $$\Delta_{K_*} = \det T = -6912 = -2^8 \cdot 3^3 = -3 \cdot 48^2 = \frac{\Delta(f_*)}{8^2}.$$
   Thus **all ramification in $K_*$ is confined strictly to the binary carry prime $p=2$ and Eisenstein prime $p=3$**; every prime $p \ge 5$ is unramified.
3. **Exact commuting rank-2 Dirichlet unit lattice $\langle -1, u_1, u_2 \rangle \subset \mathcal{O}_{K_*}^\times$:**
   $$u_1 = \frac{(\alpha+1)^2}{2} \quad (N(u_1) = +1,\; u_1^2 = 1 - \alpha + \alpha^3 \in \mathbb{Z}[\alpha]^\times), \qquad u_2 = \frac{\alpha^3 - \alpha^2 + 5\alpha - 1}{4} \quad (N(u_2) = -1)$$
   have exact commuting $4\times 4$ integer matrices $U_1, U_2 \in \mathrm{GL}_4(\mathbb{Z})$ with minimal polynomials $U_1^4 + 4U_1^3 + 18U_1^2 - 20U_1 + I = 0$ and $U_2^4 + 4U_2^3 + 6U_2^2 + 8U_2 - I = 0$. Using exact IVT real-root localization $r_1 \in (-2,-1)$, $r_2 \in (0, 2/5)$ (giving $0 < |u_1(r_1)|, |u_1(r_2)| < 1$, $|u_2(r_1)| > 1$, $0 < |u_2(r_2)| < 1$), we prove **purely algebraically** (zero logarithms, zero floating point) that for all $m, n \in \mathbb{Z}$,
   $$|u_1(r_1)|^m |u_2(r_1)|^n = 1 \;\land\; |u_1(r_2)|^m |u_2(r_2)|^n = 1 \;\implies\; m = n = 0,$$
   certifying that $\{u_1, u_2\}$ spans the full Dirichlet rank $r_1 + r_2 - 1 = 2$ lattice of Minkowski translation isometries on the norm-$1$ Lorentzian hypersurface of $K_*$ (Dirichlet regulator $R(u_1, u_2) \approx 6.56177$).

---

## Theorem 8: All-Orders Nonlinear Colliding Gravitational Waves on $K_*$ — 2D Ernst Chiral Sigma Model, Frobenius Integrability, Ehlers–Geroch Symmetry & Exact Nutku–Halil Solution

Extending Theorem 6 from one null coordinate $u$ to **colliding gravitational waves** depending on both null coordinates $(u, v)$ of the $r_2 = 1$ complex light-cone $(X^0, X^3)$:
$$ds^2 = 2 e^{-F(u,v)} du\,dv - \rho(u,v) M_{ij}(u,v)\,dX^i dX^j, \qquad \det M \equiv 1,$$
where $M(x, y) \in \mathrm{SL}_2(\mathbb{R})/\mathrm{SO}(2)$ acts on the $r_1 = 2$ real embeddings $(X^1, X^2)$ in Poincaré $\mathbb{H}^2$ coordinates $z = x + i y$.

**Theorem (`colliding_sl2_ernst_sigma_model_ehlers_geroch_and_nutku_halil`).**
1. **Exact transverse vacuum Einstein equivalence:** $g^{ij} R_{ij} = -\frac{2 e^F}{\rho}\rho_{uv}$, and $(R_{22} = R_{23} = R_{33} = 0) \iff (\rho_{uv} = 0 \;\land\; E_x = 0 \;\land\; E_y = 0)$, where $(E_x, E_y)$ is the exact 2D Ernst / $\mathbb{H}^2$ chiral sigma-model equation $2\rho z_{uv} + \rho_u z_v + \rho_v z_u + \frac{2i\rho}{\operatorname{Im} z} z_u z_v = 0$.
2. **Exact Frobenius integrability & automatic $R_{uv} = 0$ (4D nonlinear Bianchi compatibility):** Solving $R_{uu} = 0$ for $F_u$ and $R_{vv} = 0$ for $F_v$, on the Ernst shell ($\rho_{uv} = 0, E_x = E_y = 0$) both cross-derivatives coincide identically with $R_{uv} = 0$:
   $$\partial_v(F_u) = \partial_u(F_v) = \frac{x_u x_v + y_u y_v}{2 y^2} - \frac{\rho_u \rho_v}{2 \rho^2}.$$
3. **Exact $\mathrm{GL}_2^+(\mathbb{R})/\mathrm{SL}_2(\mathbb{R})/\mathrm{SL}_2(\mathbb{Z})$ Ehlers–Geroch symmetry:** Under every Möbius map $W = \frac{az+b}{cz+d}$ ($ad-bc \neq 0$), the Poincaré bilinear form $W_u \overline{W_v}/\operatorname{Im}(W)^2 = z_u \overline{z_v}/\operatorname{Im}(z)^2$ is strictly invariant (preserving $F_u, F_v, F_{uv}$) and the complex Ernst operator transforms covariantly:
   $$E_{\mathbb{C}}(W) = \frac{ad - bc}{(cz + d)^2}\,E_{\mathbb{C}}(z), \qquad E_{\mathbb{C}}(z) = 0 \implies E_{\mathbb{C}}(W) = 0.$$
4. **Exact non-collinear Nutku–Halil / Khan–Penrose colliding gravitational wave solution (locally isometric to the Kerr black hole interior):** For any relative polarization angle $(\cos\alpha, \sin\alpha)$ ($\cos^2\alpha + \sin^2\alpha = 1$) and $(P, Q)$ with $P^2 + Q^2 < 1$,
   $$x_{\mathrm{NH}}(P, Q) = \frac{2\sin\alpha\,Q}{(1+\cos\alpha\,P)^2 + \sin^2\alpha\,Q^2}, \qquad y_{\mathrm{NH}}(P, Q) = \frac{1 - \cos^2\alpha\,P^2 - \sin^2\alpha\,Q^2}{(1+\cos\alpha\,P)^2 + \sin^2\alpha\,Q^2} > 0$$
   satisfies **both** exact nonlinear Legendre–Ernst PDEs identically, reduces at $(\cos\alpha,\sin\alpha)=(1,0)$ to the collinear Khan–Penrose wave $(0, \frac{1-P}{1+P})$, while $\rho(a,b) = \cos(a+b)\cos(a-b) = \frac{1}{2}(\cos 2a + \cos 2b)$ solves $\rho_{ab} = 0$ and hits the focusing singularity $\rho = 0$ at $a + b = \pi/2$ ($P = 1$).

---

## Theorem 9: Exact Class Number $h(K_*) = 1$ (PID/UFD) and Dedekind Zeta Residue Closure of $K_*$

**Theorem (`unifying_quartic_class_number_one_pid_and_zeta_residue`).** For the maximal order $\mathcal{O}_{K_*}$ of $K_* = \mathbb{Q}[x]/(x^4+6x^2+8x-3)$ ($\Delta_{K_*} = -6912 = -2^8 \cdot 3^3$):
1. **Exact Minkowski bound $< 10$:** $M_{K_*} = \frac{4!}{4^4}\left(\frac{4}{\pi}\right)\sqrt{6912} = \frac{18\sqrt{3}}{\pi} \approx 9.92392 < 10$.
2. **Exact principal prime ideal certificates for every prime $p \le 9$ ($p \in \{2, 3, 5, 7\}$):**
   - $p = 2$: $\det(b_3) = -2$ and $b_3^4 = 2 Q_2$ with $Q_2 \in \mathrm{GL}_4(\mathbb{Z})$, $\det Q_2 = +1 \implies (2) = (b_3)^4$ (principal).
   - $p = 3$: $\det(b_1) = -3$, $\det(b_3 - b_1) = +3$, $(-b_1)(b_3 - b_1)^3 = 3 Q_3$ with $Q_3 \in \mathrm{GL}_4(\mathbb{Z})$, $\det Q_3 = -1$, and $(\operatorname{adj}(b_3 - b_1)\cdot b_1)_{0,0} = 14 \not\equiv 0 \pmod 3 \implies \nexists R \in M_4(\mathbb{Z}),\; b_1 = (b_3 - b_1)R \implies (3) = (b_1)(b_3 - b_1)^3$ (both distinct primes principal).
   - $p = 5$: inert of norm $625 > 10$ (Theorem 1).
   - $p = 7$: $\det(b_2 - b_3) = +7 \implies \mathfrak{p}_7 = (b_2 - b_3)$ (the unique norm-$7$ prime ideal since $7 \nmid 8$ and Theorem 7) is principal.
3. **Zero class-group obstruction & Dedekind zeta residue closure:** Hence **$h(K_*) = 1$** ($\mathcal{O}_{K_*}$ is a PID/UFD), so every finite-place adelic divisor in Theorem 4's volume law is generated by a global element $\alpha \in \mathcal{O}_{K_*}$ (unique up to Minkowski unit translations $\mathcal{O}_{K_*}^\times$), and the Analytic Class Number Formula ($w_{K_*} = 2$) locks
   $$\operatorname{Res}_{s=1}\zeta_{K_*}(s) = \frac{2^2 (2\pi)^1 \cdot 1 \cdot R_{K_*}}{2\sqrt{6912}} = \frac{\pi\,R_{K_*}}{12\sqrt{3}}.$$

---

## Verification

- **Python (`9/9 PASS`):** `python3 papers/25-Spacetime-and-Gravity-from-Communication-Constraints/verify_adelic_monge_ampere.py`
- **Lean 4.36.0 + `leanchecker` + `#epoch5_audit` (`9/9 PASS`, zero warnings, zero `sorry`, zero custom axioms):**
  - Source: [`lean/AdelicMongeAmpereUnification.lean`](lean/AdelicMongeAmpereUnification.lean)
  - Audit: [`lean/AuditAdelicMongeAmpere.lean`](lean/AuditAdelicMongeAmpere.lean)
  - Runner: `bash papers/25-Spacetime-and-Gravity-from-Communication-Constraints/lean/verify_adelic_monge_ampere.sh`
