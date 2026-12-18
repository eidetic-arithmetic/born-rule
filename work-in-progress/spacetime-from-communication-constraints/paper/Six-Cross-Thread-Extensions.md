# Six Cross-Thread Extensions: Invisible-Radical Dark Matter, Reuse-Priced Dark Energy, Radical-Banach Pre-Geometry, Decidability Censorship, BSD Black Holes, and the Number-Field Lorentzian Hessian Theorem

This note records six concrete mathematical constructions connecting [`Spacetime-and-Gravity-from-Communication-Constraints.tex`](Spacetime-and-Gravity-from-Communication-Constraints.tex) (Paper 25) and [`ATG-Five-Fronts-Spacetime-Program.md`](ATG-Five-Fronts-Spacetime-Program.md) to other active threads across the repository (Papers 13, 14, 16, 17, 20, 21, 22, 24, 27, 29, and 30). All six constructions are verified in [`verify_six_wild_ideas.py`](verify_six_wild_ideas.py) (6/6 PASS).

---

## 1. Dark Matter as Arithmetically Invisible Prime-Power Radicals
*(Paper 24 + Paper 22 / Eidetic Langlands + Paper 25 O2 & ATG Front 1)*

### Theorem 1.1 (Trace-Invisible, Positively Gravitating Pure Radicals)
Let $K = \mathbb{Q}(p^{1/e})$ ($p$ prime, $e \ge 2$) and consider a pure radical element $x = b\,p^{1/e}$ ($b > 0$) represented by its left-multiplication operator $L_x \in M_e(\mathbb{R})$ in the power basis $\{1, \theta, \dots, \theta^{e-1}\}$ ($\theta = p^{1/e}$). Then:
1. **Strict invisibility to all $m$-point trace probes for $m < e$:**
   $$\operatorname{Tr}(L_x^m) = 0 \quad \text{for every } 1 \le m < e.$$
   In particular, for the Born-rule cubic field $\mathbb{Q}(2^{1/3})$ ($e = 3$), $x = b \cdot 2^{1/3}$ is simultaneously invisible to **both** 1-point linear traces ($\operatorname{Tr}(L_x) = 0$) and 2-point quadratic traces ($\operatorname{Tr}(L_x^2) = 0$).
2. **First visibility at the $e$-point nonlinear probe:**
   $$\operatorname{Tr}(L_x^e) = e\,p\,b^e > 0, \qquad \det(L_x) = (-1)^{e-1} p\,b^e \neq 0.$$
3. **Strictly positive Hilbert–Schmidt energy:**
   $$\|L_x\|_F^2 = \operatorname{Tr}(L_x^T L_x) = (p^2 + e - 1)\,b^2 > 0.$$

By Paper 25 O2 (`o2_horizon_gsl_closes_dark_sector`) and Front 1, any positive-energy sector must gravitate with universal $G_{\mathrm{eff}}$ and trigger the 3-to-2 ATG sharing discount $\delta_{\mathrm{ATG}} = \frac{\tau^2}{288} G_{00}$—even when every linear/additive probe (Paper 24) and $m < e$ trace probe vanishes identically.

---

## 2. Dark Energy ($\Lambda > 0$) and the Irreducible Price of Reusing Spacetime
*(Paper 17 + Paper 20 + Paper 25 §9 & ATG Front 4)*

In Paper 25 §9 (`mobius_rg_flow_and_arcsine_fixed_point_selection`), maintaining a conjugate-port quantum record across geometric scale-doublings $Q_n = Q_0 b^{n/2}$ ($b > 1$) incurs the gapped witness replacement cost $c_n = \frac{1}{4 Q_n^2(Q_n^2 + 1)}$.

### Proposition 2.1 (Exact Reuse Tail Scaling vs. $\Lambda \ell_P^2$)
Across $N = 2\log_b(M_P / H_0)$ scale-doublings from the Hubble scale $H_0 = \sqrt{\Lambda/3}$ to the Planck scale $M_P$, the exact truncation residual of the conjugate-port reuse bill satisfies:
$$R_{\mathrm{tail}}(N) := \sum_{n=N}^{\infty} \frac{1}{4 b^n (b^n + 1)} \sim \frac{b^2}{4(b^2 - 1)}\,b^{-2N} = \frac{b^2}{4(b^2 - 1)}\left(\frac{H_0}{M_P}\right)^4 = \frac{b^2}{36(b^2 - 1)}\,(\Lambda \ell_P^2)^2.$$
For exact scale-doubling ($b = 2$), $R_{\mathrm{tail}}(N) \sim \frac{1}{3}(H_0/M_P)^4 = \frac{1}{27}(\Lambda \ell_P^2)^2$. Requiring $R_{\mathrm{tail}}(N) \le \epsilon$ bounds $\Lambda \ell_P^2 \le 3\sqrt{3\epsilon}$, while combining an irreducible per-doubling precision floor $\delta_0 > 0$ with the Front 4 $\mathrm{dS}_4$ sharing-discount bill $O(\Lambda \ell_P^2)$ selects $\Lambda \ell_P^2 = \Theta(\delta_0)$.

---

## 3. Pre-Geometric UV Spacetime as a Simple Radical Banach Algebra
*(Paper 27 `Zelazko / R7` + Paper 25 §9 Stieltjes Shear Budget)*

A **simple radical Banach algebra** (Paper 27) has spectral radius $\rho(x) = 0$ for every $x$, hence **empty Gelfand spectrum** ($\mathrm{Spec}(A) = \emptyset$): zero nonzero multiplicative linear functionals (characters = spacetime points).

### Proposition 3.1 (Exact Volterra Character-Birth Transition under Rank-1 Shear)
Let $(Vf)(x) = \int_0^x f(t)\,dt$ be the Volterra operator on $L^2([0,1])$, which generates a commutative radical Banach algebra with $\rho(V) = 0$ (no nonzero characters/eigenvalues). Perturbing $V$ by a rank-1 shear/coupling $T_A := V + A\,|1\rangle\langle 1|$ ($A \ge 0$) yields the exact resolvent identity
$$\langle 1 | (\lambda I - V)^{-1} | 1 \rangle = \int_0^1 \frac{1}{\lambda} e^{x/\lambda}\,dx = e^{1/\lambda} - 1,$$
so the characteristic equation $1 - A(e^{1/\lambda} - 1) = 0$ has:
- **Zero nonzero solutions** at $A = 0$ (pure radical / pointless phase), and
- **A unique positive eigenvalue / character** $\lambda_*(A) = \dfrac{1}{\ln(1 + 1/A)} > 0$ for every $A > 0$.

This provides an explicit operator-algebraic realization of Paper 25 §9's Stieltjes shear-budget threshold ($K(z) > 0$ vs. $K(z_*) = 0$), reinterpreting the UV-to-IR transition as the **precipitation of spacetime points (characters)** when a radical algebra is perturbed past its sharp boundary.

---

## 4. Cosmic Censorship & NEC as a Sublinear-Sharing / Decidability Firewall
*(Paper 21 + Paper 13 + ATG Fronts 2 & 4)*

Combining Front 2 (Theorem 2.2: sublinear $k$-terminal sharing $S_k(B(R)) \le C R k^\gamma \implies$ metric doubling & polynomial growth) with Front 4 (Theorem 4.1: exact $\mathrm{dS}_4/\mathrm{AdS}_4$ diamond bounds):
- **Positive energy ($G_{00} \ge 0$, NEC satisfied):** $\Phi_3(\tau)/\Phi_2(\tau) \le \frac{3\sqrt{3}}{4} < \frac{3}{2}$ uniformly at all proper times; the doubling bound holds and the causal diamond remains polynomially bounded.
- **Negative energy ($G_{00} = -3H^2 < 0$, $\mathrm{AdS}_4$ caustic at $\tau \to \pi/H$):** Setting $\tau = \frac{\pi}{H}(1 - \epsilon)$, the midpoint spatial radius diverges as $Hr = \operatorname{arcsinh}(\tan(\frac{\pi}{2}(1-\epsilon))) \sim \ln\frac{4}{\pi\epsilon}$, the waist area blows up as $\sinh^2(Hr) \sim \epsilon^{-2}$, and $\Phi_3/\Phi_2 \to \frac{3}{2}$ (the exact expander ceiling), allowing exponentially many $R/2$-separated terminals inside one finite-proper-time diamond and breaking Front 2's doubling firewall.

*Open conjecture:* Formalizing whether breaking Front 2's doubling bound inside a finite proper-time diamond allows solving Paper 21's quartic undecidable / Paper 13's super-polynomial circuit problems in finite proper time would turn Cosmic Censorship / NEC into a complexity-theoretic no-go theorem.

---

## 5. Elliptic Curves & BSD as "Arithmetic Black Holes"
*(Paper 16 + Paper 29 + Paper 30)*

For an elliptic curve $E/\mathbb{Q}$ with $p$-Selmer exact sequence $0 \to E(\mathbb{Q})/pE(\mathbb{Q}) \to \mathrm{Sel}_p(E) \to \Sha(E)[p] \to 0$, elements of $\Sha(E)[p]$ are **locally trivial at every place $v$ ($\mathbb{R}$ and every $\mathbb{Q}_p$)** yet globally nontrivial—the exact arithmetic analogue of black-hole interior microstates hidden behind a locally flat horizon.

### Proposition 5.1 (Paper 16 Universal Probe Deficit from $\Sha(E)[p]$)
Applying Paper 16's universal finite-module probe recovery bound $g(r, a, b) = \bigl(1 + (a/b)^{1/(r-1)}\bigr)^{1-r}$ (embedding dimension $r \ge 2$, generator count $a = \dim_{\mathbb{F}_p}\mathrm{Sel}_p(E) = r_{\mathrm{MW}} + s_{\Sha}$, and $b = r_{\mathrm{MW}}$ visible global-rank probes):
- When $\Sha(E)[p] = 0$ ($s_{\Sha} = 0$), recovery saturates Paper 16's exact Gorenstein floor $g(r, r_{\mathrm{MW}}, r_{\mathrm{MW}}) = 2^{1-r}$ (zero information deficit).
- Whenever $\Sha(E)[p] \neq 0$ ($s_{\Sha} \ge 2$ by Cassels–Tate), recovery drops strictly below the Gorenstein floor with positive hidden-information deficit:
  $$\Delta I_{\Sha} := \log_2\!\left(\frac{2^{1-r}}{g(r, r_{\mathrm{MW}} + s_{\Sha}, r_{\mathrm{MW}})}\right) = (r - 1)\log_2\!\left(\frac{1 + (1 + s_{\Sha}/r_{\mathrm{MW}})^{1/(r-1)}}{2}\right) > 0.$$

---

## 6. Cubic Relativity & the General Number-Field Lorentzian Hessian Theorem
*(Paper 14 + Paper 26 + Paper 25 §8)*

### Theorem 6.1 (Number-Field Lorentzian Hessian Theorem)
Let $K/\mathbb{Q}$ be a number field of degree $n = r_1 + 2 r_2$ ($r_1$ real embeddings, $r_2$ conjugate pairs of complex embeddings), discriminant $\Delta_K$, and integral-basis norm form $N_{K/\mathbb{Q}}(x) = \prod_{i=1}^{r_1} \lambda_i(x) \prod_{j=1}^{r_2} |\mu_j(x)|^2$. On the entire open set $\{x \in \mathbb{R}^n : N_{K/\mathbb{Q}}(x) \neq 0\}$, the logarithmic Hessian metric $H_{ab}(x) := \partial_a \partial_b \log|N_{K/\mathbb{Q}}(x)|$ satisfies:
1. **Exact signature:**
   $$\operatorname{signature}\bigl(\operatorname{Hess}\log|N_{K/\mathbb{Q}}(x)|\bigr) = (r_2,\; r_1 + r_2).$$
2. **Exact determinant:**
   $$\det\bigl(\operatorname{Hess}\log|N_{K/\mathbb{Q}}(x)|\bigr) = \frac{(-1)^{r_1}\,\Delta_K}{N_{K/\mathbb{Q}}(x)^2}.$$

*Proof.* Change coordinates to the $n$ real embedding coordinates $(\lambda_1, \dots, \lambda_{r_1}, u_1, v_1, \dots, u_{r_2}, v_{r_2})$ where $\mu_j = u_j + i v_j$. The Jacobian determinant squared is $|\Delta_K| / 2^{2r_2}$. In these coordinates, $\log|N| = \sum_{i=1}^{r_1} \log|\lambda_i| + \sum_{j=1}^{r_2} \log(u_j^2 + v_j^2)$ separates into block-diagonal form:
- Each real embedding contributes the $1\times 1$ block $-\lambda_i^{-2} < 0$, signature $(0+, 1-)$.
- Each complex pair contributes the $2\times 2$ Hessian of the harmonic function $\log(u_j^2 + v_j^2)$, which is traceless with eigenvalues $\pm 2/(u_j^2 + v_j^2)$, signature $(1+, 1-)$ and determinant $-4 / |\mu_j|^4$.
Summing signatures gives $(r_2,\; r_1 + r_2)$. Multiplying block determinants by $|\Delta_K|/2^{2r_2}$ cancels $4^{r_2}$ against $2^{2r_2}$ and gives $(-1)^{r_1 + r_2}|\Delta_K| / N^2 = (-1)^{r_1}\Delta_K / N^2$ since $\operatorname{sgn}(\Delta_K) = (-1)^{r_2}$. $\square$

### Corollary 6.2 (Born-Rule Cubic $(1,2)$ and Uniqueness of $(r_1, r_2) = (2, 1)$ for $4$D Lorentzian Signature)
1. **Totally real cubic ($r_1 = 3, r_2 = 0$, e.g. $x^3 - 3x + 1$):** signature $(0, 3)$ — purely Euclidean, no light cone.
2. **Born-rule mixed cubic $\mathbb{Q}(2^{1/3})$ ($r_1 = 1, r_2 = 1$, $N_3 = a^3 + 2b^3 + 4c^3 - 6abc$, $\Delta = -108$):** exact **$(1, 2)$ Lorentzian signature** everywhere on $\{N_3 \neq 0\}$, with
   $$\det\bigl(\operatorname{Hess}\log N_3(a,b,c)\bigr) = \frac{+108}{N_3(a,b,c)^2} = \frac{-36\det G_{\mathrm{Bridge\,0}}}{N_3(a,b,c)^2}.$$
3. **Exact $4$D Lorentzian signature $(1, 3)$:** $\operatorname{Hess}(\log|N_{K/\mathbb{Q}}|)$ has signature $(1, 3)$ **if and only if $(r_1, r_2) = (2, 1)$** (a mixed quartic number field of degree $4$, e.g. $\mathbb{Q}(2^{1/4})$ with $\Delta = -2048$ and $\det(\operatorname{Hess}\log N_4)|_{\mathrm{id}} = -2048$).

---

## Verification

Run `python3 papers/25-Spacetime-and-Gravity-from-Communication-Constraints/verify_six_wild_ideas.py` (6/6 PASS).
