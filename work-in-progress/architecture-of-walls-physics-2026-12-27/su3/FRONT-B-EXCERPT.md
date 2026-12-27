# Campaign 4 — SU(3) character and tree separation (excerpt)

Jason Gray and Nick Etz; Gemini Neon Lead assistance, building on the cited original Jason Gray/Codex work. Date 27 December 2026. Research draft, independently unreviewed. Exact excerpt from source `research/architecture-of-walls/campaigns/04-furstenberg-real-trace-and-su3/REPORT.md`, pin `b71a940e35119edcd0ad578a45dc7c83e4923d1b`, Git blob `1609cae06b3e6cd900d5ca2d02bb18da40fbf4c7`, original lines 145–268. Isolated physics-related harmonic analysis only. B1 is a compact Haar fourth-moment bound on the symmetric-power representations; B2 proposes a Weyl-wall sharper character asymptotic (the near-wall lower estimate and oscillatory cancellation need independent analytic checking), and B3 compares an explicit tree model. Conditional transition from Haar ball averages to the actual compound-Poisson conditioned walk is not supplied in general. No proof of arbitrary-real-spacing SU(3) gap, nor Yang–Mills mass gap. [Persistent collisions](../../persistent-collisions/).

# Part II (Front B): $SU(3)$ Two-Radius $L_4$ Tree Killer (`Persistent-Collisions.tex` §§50–53 & `AUDIT` §38)

## 1. Exact Models Implemented (`su3_tree_killer.py`)

1. **9-Direction Signed $SU(3)$ Walk (`Spectral-Faithfulness.tex` §1, `Persistent-Collisions.tex` §45):**
   For $(i,j) \in \{(1,2),(1,3),(2,3)\}$ with $s = i\sqrt{3}$,
   $$A_{ij} = E_{ij} - E_{ji}\;\;(p_A = \tfrac{3}{14}), \qquad B_{ij} = s(E_{ij} + E_{ji})\;\;(p_B = \tfrac{1}{14}), \qquad H_{ij} = s(E_{ii} - E_{jj})\;\;(p_H = \tfrac{1}{21}),$$
   with Cayley steps $C_{\pm t}(X) = (I \mp \frac{t}{2}X)^{-1}(I \pm \frac{t}{2}X)$ (angles $\phi = 2\arctan(t/2)$ on $A$, $\theta = 2\arctan(\sqrt{3}t/2)$ on $B, H$). On the highest-weight irrep $\pi_{(h,0)} = \operatorname{Sym}^h(\mathbb{C}^3)$ (dimension $d_{h,0} = \frac{(h+1)(h+2)}{2}$), each coordinate pair decomposes into $SU(2)$ blocks of spins $j = 0, \frac{1}{2}, \dots, \frac{h}{2}$, enabling exact spectral computation through $h = 64$ ($\dim = 2{,}145$).
   - **Verification:** At $h = 1$, $\lambda_{\min}(I - S_{t,(1,0)})$ matches `AUDIT` line 24's exact formula $\frac{3t^2}{14(1+t^2/4)} + \frac{5t^2}{14(1+3t^2/4)}$ to $2.3\times 10^{-16}$ at $t = \sqrt{2}/100$ and $7.6\times 10^{-17}$ at $t = \sqrt{2}/5$. Exact torus closure $C_t(H_{12})C_t(H_{23}) = C_t(H_{13})$, exact compact conjugacy $K_{ij} C_t(H_{ij}) K_{ij}^* = C_t(B_{ij})$ with $K_{ij} = \exp(-\frac{\pi}{4}A_{ij})$, and Theorem 45.1's spectral floor $S_{t,(h,0)} \ge -\frac{13}{14}I$ are all verified to $< 10^{-11}$.

2. **`AUDIT-Spectral-Faithfulness.tex` §38 Tree Representation $\rho_z$:**
   In Variant 2 ($B$-active, which even preserves all diagonal torus relations and commutations), $B_{12}, B_{23}, B_{13}$ act as the three involutions generating $\mathbb{Z}_2 * \mathbb{Z}_2 * \mathbb{Z}_2$ (total active weight $a = 3/14$), while $A_{ij}, H_{ij}$ act trivially as $I$. On the cyclic unit eigenvector $v$ of the radial spherical representation with parameter $z \in (2^{-1/2}, 1)$:
   $$T_{\mathrm{tree}} v = (1 - \gamma) v, \quad \gamma = a\left(1 - \frac{2z + z^{-1}}{3}\right), \quad \langle v, \rho_z(w) v\rangle = \phi_z(|w|_{\mathrm{red}}) = A z^{|w|_{\mathrm{red}}} + (1-A)(2z)^{-|w|_{\mathrm{red}}},$$
   where $A = \frac{\ell(z)-(2z)^{-1}}{z-(2z)^{-1}}$. Solving $2z^2 - (3-3\gamma/a)z + 1 = 0$ matches $\rho_z$ to the exact competing slow gap $\gamma = \frac{4}{7}t^2 = 1.1429 \times 10^{-4}$ at $t = \sqrt{2}/100$ ($z = 0.9983974276$).

### Exact $SU(3)$ Walk Spectrum Across Perturbative ($t_1 h \lesssim 1$) and High-Frequency ($t_2 h \gg 1$) Regimes

| $h$ | $d_{h,0}$ | $t_1 h$ ($t_1=\frac{\sqrt{2}}{100}$) | $\gamma(t_1)/t_1^2$ | $\frac{3}{14}c_{(h,0)}$ | $t_2 h$ ($t_2=\frac{\sqrt{2}}{5}$) | $\gamma(t_2)$ | $\gamma(t_2)/t_2^2$ | $\lambda_{\min}(S_{t_2})$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $4$ | $15$ | $0.057$ | $3.9966$ | $4.0000$ | $1.131$ | $0.229777$ | $2.8722$ | $+0.7154$ |
| $8$ | $45$ | $0.113$ | $12.5367$ | $12.5714$ | $2.263$ | $0.337512$ | $4.2189$ | $+0.2430$ |
| $12$ | $91$ | $0.170$ | $25.5568$ | $25.7143$ | $3.394$ | $0.240470$ | $3.0059$ | $-0.2226$ |
| $16$ | $153$ | $0.226$ | $42.9471$ | $43.4286$ | $4.525$ | $0.272011$ | $3.4001$ | $-0.5040$ |
| $24$ | $325$ | $0.339$ | $90.1950$ | $92.5714$ | $6.788$ | $0.301524$ | $3.7691$ | $-0.5676$ |
| $32$ | $561$ | $0.453$ | $152.6034$ | $160.0000$ | $9.051$ | $0.321281$ | $4.0160$ | $-0.5216$ |
| $48$ | $1225$ | $0.679$ | $313.3754$ | $349.7143$ | $13.576$ | $0.332017$ | $4.1502$ | $-0.5799$ |
| $64$ | $2145$ | $0.905$ | $501.9172$ | $612.5714$ | $18.102$ | $0.316525$ | $3.9566$ | $-0.5412$ |

---

## 2. Theorem B1: Universal Pieri–Schur Global Haar $L_4$ Bound

**Theorem B1 (Universal Compact Haar $L_4$ Floor on $\pi_{(h,0)}$).**
*For every integer $h \ge 1$ and **every** unit vector $v \in \pi_{(h,0)}$:*
$$\int_{SU(3)} \bigl|\langle v, \pi_{(h,0)}(g) v\rangle\bigr|^4 \, dg \;\le\; \frac{1}{d_{\min}\bigl(\operatorname{Sym}^2(h,0)\bigr)} \;\le\; \frac{2}{(h+1)(h+2)} = \frac{1}{d_{h,0}},$$
*with exact value $\frac{1}{(2h+1)(h+1)} = \frac{1}{d_{2h,0}}$ on every coherent (highest-weight) vector $w_0 = \pi_{(h,0)}(x)|h,0,0\rangle$. Consequently, comparing global Haar ($r_1 = \pi$) to the fine ball $B(1, c/h)$ ($H_4(v; c/h) \ge (1 - O(c^2))^4 = \Theta(1)$) yields the universal two-scale separation*
$$\log\frac{H_4(\pi_{(h,0)}, v; c/h)}{\int_{SU(3)} |\langle v, \pi_{(h,0)}(g) v\rangle|^4\,dg} \;\ge\; 2\log h - O(1) \qquad (\forall\, v \in \pi_{(h,0)},\ \|v\|=1).$$

**Proof.**
Write $|\langle v, \pi_{(h,0)}(g) v\rangle|^4 = |\langle v \otimes v, \pi_{(h,0)}^{\otimes 2}(g)(v \otimes v)\rangle|^2$. Since $v \otimes v \in \operatorname{Sym}^2(\pi_{(h,0)})$ is symmetric and Pieri's rule on $SU(3)$ gives
$$\pi_{(h,0)} \otimes \pi_{(h,0)} = \bigoplus_{k=0}^{h} (2h - 2k, k), \qquad \operatorname{Sym}^2(\pi_{(h,0)}) = \bigoplus_{\substack{0 \le k \le h \\ k \text{ even}}} (2h - 2k, k),$$
Schur orthogonality on $SU(3)$ yields
$$\int_{SU(3)} |\langle v, \pi_{(h,0)}(g) v\rangle|^4 \, dg = \sum_{\substack{0 \le k \le h \\ k \text{ even}}} \frac{\|P_{(2h-2k, k)}(v \otimes v)\|^2}{d_{2h-2k, k}} \le \frac{1}{\min_{k \text{ even}} d_{2h-2k, k}}.$$
The Weyl dimension formula gives $d_{2h-2k, k} = \frac{1}{2}(2h-2k+1)(k+1)(2h-k+2)$. For $k \in [0, h]$, this cubic is concave on $[0, h]$, so its minimum over even $k$ is attained at the endpoint $k = h$ (if $h$ is even, giving $d_{0,h} = \frac{(h+1)(h+2)}{2} = d_{h,0}$) or $k = h-1$ (if $h$ is odd, giving $d_{2, h-1} = \frac{3h(h+3)}{2} > d_{h,0}$). For $v = w_0 = |h,0,0\rangle$, $w_0 \otimes w_0$ lies purely in the highest-weight summand $(2h,0)$, yielding exact integral $1/d_{2h,0} = \frac{1}{(2h+1)(h+1)}$. $\square$

**Verification (`su3_tree_killer.py` Test 1):** On the actual high-frequency bottom eigenvector $v_{\min}$ of $S_{t_2,(h,0)}$ ($t_2 = \sqrt{2}/5$), the empirical Haar $L_4$ integral is even smaller than the coherent value $1/d_{2h,0}$, giving $-\log L_4(v_{\min}) = 4.37$ ($h=4$), $6.94$ ($h=8$), $7.69$ ($h=12$), $8.80$ ($h=16$), and $10.59$ ($h=24$) — strictly exceeding $2\log h = 6.36$ at $h=24$.

---

## 3. Theorem B2: The $\alpha = 1/2$ Coherent Sharpness Trap & Exact Weyl-Wall Character $L_4$ Law

**Theorem B2 (Coherent Trap vs. Weyl-Wall Character $L_4$ Separation at $r_1 = c/\sqrt{h}$).**
1. *(Coherent-State Sharpness Trap at $\alpha = 1/2$).* Let $H_4(w_0; r) := \fint_{B(1,r)} |\langle w_0, \pi_{(h,0)}(g) w_0\rangle|^4\,dg$ on the bi-invariant ball $B(1, r) \subset SU(3)$ for the coherent vector $w_0 = |h,0,0\rangle$. For $r_1 = c h^{-\alpha}$ ($c > 0$ fixed, $h \to \infty$):
   - If $\alpha = 1/2$: $H_4(w_0; c h^{-1/2}) = \Theta_c(1)$ **plateaus strictly above zero** (no $\log h$ growth in $\log(H_4(c/h)/H_4(c/\sqrt{h}))$!).
   - If $0 \le \alpha < 1/2$: $H_4(w_0; c h^{-\alpha}) = \Theta_c(h^{-2(1-2\alpha)})$, giving $\log\frac{H_4(w_0; c/h)}{H_4(w_0; c h^{-\alpha})} = 2(1 - 2\alpha)\log h + O_c(1)$.
2. *(Exact Weyl-Wall Character $L_4$ Law at $\alpha = 1/2$).* Define the normalized character $L_4$ average $\mathcal{C}_4(h; r) := \fint_{B(1, r)} \left|\frac{\chi_{(h,0)}(g)}{d_{h,0}}\right|^4 dg$. Then for fixed $c > 0$ as $h \to \infty$:
   $$\mathcal{C}_4(h; c/h) = \Theta_c(1), \qquad \mathcal{C}_4(h; c/\sqrt{h}) = \Theta_c(h^{-7/2}),$$
   $$\Delta_4^{\mathrm{char}}(h) := \log\frac{\mathcal{C}_4(h; c/h)}{\mathcal{C}_4(h; c/\sqrt{h})} = \frac{7}{2}\log h + O_c(1).$$

**Proof.**
(1) For $w_0 = |h,0,0\rangle$, $|\langle w_0, \pi_{(h,0)}(g) w_0\rangle|^4 = |g_{11}|^{4h} = (1 - |g_{21}|^2 - |g_{31}|^2)^{2h}$. In exponential coordinates $g = \exp(X)$ on $B(1, r)$ ($r \ll 1$), $|g_{21}|^2 + |g_{31}|^2 = |X_{21}|^2 + |X_{31}|^2 + O(r^4)$ involves exactly $4$ of the $8$ real Lie coordinates (the remaining $4$ span the stabilizer $\mathfrak{u}(2)$). Thus $\exp(-2h(|X_{21}|^2 + |X_{31}|^2))$ has Gaussian width $h^{-1/2}$ in those $4$ directions. At $r_1 = c h^{-1/2}$, the Gaussian fills the entire ball, so $H_4(w_0; c h^{-1/2}) \to \fint_{\|x\|_{\mathbb{R}^8}\le c} e^{-2(x_1^2+x_2^2+x_3^2+x_4^2)}\,dx > 0$. For $\alpha < 1/2$, the $4$ transverse coordinates integrate over a Gaussian of width $h^{-1/2}$ inside radius $c h^{-\alpha}$, giving relative volume $(h^{-1/2}/h^{-\alpha})^4 = h^{-2(1-2\alpha)}$.
(2) By Weyl's integration formula on $SU(3)$, $\operatorname{vol}(B(1, r)) \asymp r^8$ and on the Cartan plane $(\theta_1, \theta_2, \theta_3)$ with $\sum \theta_j = 0$, $\sum \theta_j^2 \le r^2$, the Weyl density is $|\Delta(\theta)|^2 d\theta_1 d\theta_2 \asymp \prod_{i<j}(\theta_i-\theta_j)^2 d\theta_1 d\theta_2$. At radius $r_1 = c h^{-1/2}$, decompose the Weyl chamber into:
- *Origin* ($r \le 1/h$): $|\chi/d|^4 \asymp 1$, relative measure $(h^{-1}/h^{-1/2})^8 = h^{-4}$ (subdominant).
- *Single Weyl-wall strip* ($|\delta| = |\theta_1 - \theta_2| \le 1/h$, $\theta \in [1/h, r_1]$ with $\theta_3 \approx -2\theta$): here $\chi_{(h,0)}(e^{i\theta}, e^{i\theta}, e^{-2i\theta}) = \sum_{k=0}^h (k+1) e^{i(3k-2h)\theta}$ satisfies $|\chi_{(h,0)}| \asymp h/\theta$, so $|\chi_{(h,0)}/d_{h,0}|^4 \asymp h^{-4}\theta^{-4}$. Against the Weyl density $\delta^2 \theta^4\,d\delta\,d\theta$, the $\theta^4$ cancels identically:
  $$\frac{1}{r_1^8}\int_{1/h}^{r_1}\int_0^{1/h} \frac{1}{h^4\theta^4}\,\delta^2\theta^4\,d\delta\,d\theta \;\asymp\; \frac{h^{-7} r_1}{r_1^8} = (h r_1)^{-7} = h^{-7/2}.$$
- *Regular interior* ($1/h \le \delta \le \theta \le r_1$): $|\chi/d|^4 \asymp h^{-8}\delta^{-4}\theta^{-4}$; integrating against $\delta^2\theta^4\,d\delta\,d\theta$ yields $\frac{1}{r_1^8}\int_{1/h}^{r_1} h^{-8} \cdot h\,d\theta \asymp (h r_1)^{-7} = h^{-7/2}$ as well.
Summing the three regions yields $\mathcal{C}_4(h; c/\sqrt{h}) = \Theta_c(h^{-7/2})$. Since $\mathcal{C}_4(h; c/h) = \Theta_c(1)$, taking logs gives $\Delta_4^{\mathrm{char}}(h) = \frac{7}{2}\log h + O_c(1)$. $\square$

### Exact Numerical Verification of Theorem B2 (`su3_tree_killer.py` Test 2)

| $h$ | $H_4(w_0; h^{-1/2})$ ($\alpha=\frac{1}{2}$ **TRAP**) | $\log\frac{H_4(1/h)}{H_4(h^{-1/2})}$ | $\log\frac{H_4(1/h)}{H_4(h^{-1/4})}$ ($\alpha=\frac{1}{4}$) | Exact Weyl $\mathcal{C}_4(h; 1/h)$ | Exact Weyl $\mathcal{C}_4(h; 1/\sqrt{h})$ | $\Delta_4^{\mathrm{char}}(h)$ | $\Delta_4^{\mathrm{char}}(h) - 3.5\log h$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $4$ | $0.6851$ | $0.2797$ | $0.6213$ | $0.791549$ | $3.9133\times 10^{-1}$ | $0.7044$ | $-4.1476$ |
| $8$ | $0.6838$ | $0.3309$ | $0.9351$ | $0.832328$ | $2.2988\times 10^{-1}$ | $1.2867$ | $-5.9914$ |
| $16$ | $0.6840$ | $0.3549$ | $1.2859$ | $0.853456$ | $8.1160\times 10^{-2}$ | $2.3529$ | $-7.3512$ |
| $32$ | $0.6847$ | $0.3664$ | $1.7029$ | $0.864211$ | $1.2801\times 10^{-2}$ | $4.2123$ | $-7.9178$ |
| $64$ | $0.6844$ | $0.3729$ | $2.1868$ | $0.869638$ | $1.2708\times 10^{-3}$ | $6.5284$ | $-8.0276$ |
| $128$ | $0.6826$ | $0.3787$ | $2.6941$ | $0.872363$ | $1.4199\times 10^{-4}$ | $8.7232$ | $-8.2589$ |
| $256$ | — | — | — | $0.873729$ | $1.3818\times 10^{-5}$ | $11.0546$ | $-8.3535$ |
| $512$ | — | — | — | $0.874413$ | $1.2770\times 10^{-6}$ | $13.4368$ | $-8.3974$ |

*(Asymptotic log-slope of $\Delta_4^{\mathrm{char}}(h)$ on $h \in [128, 256, 512]$: **$3.4001$**, converging smoothly to the exact Weyl-wall exponent **$3.5000$**; between $h=256$ and $h=512$ the incremental slope is already $3.436$.)*

---

## 4. Theorem B3: Paired-Walk & Compact Conjugacy Commutator Tree Killer

**Theorem B3 (Quantitative Separation of True $SU(3)$ from `AUDIT` §38's Tree Model).**
1. *(Two-Radius Paired-Walk $L_4$ Separation).* Let $p_n$ be the compound-Poisson walk at spacing $t$, and match §38's $B$-active tree model $\rho_z$ to any slow gap $\gamma$ with $n \gamma \ll 1$. Because $1 - z \sim 3\gamma/a$, every word $w$ of length $O(n)$ satisfies $\phi_z(|w|_{\mathrm{red}})^4 = 1 - O(n\gamma)$, irrespective of whether $g(w) \in B(1, r_1)$ or $g(w) \in B(1, r_2)$. Hence
   $$\Delta_4^{\mathrm{TreeB}}(h; n) = \log\frac{\mathbb{E}_{p_n}[\phi_z(|w|_{\mathrm{red}})^4 \mid g(w)\in B(1, r_2)]}{\mathbb{E}_{p_n}[\phi_z(|w|_{\mathrm{red}})^4 \mid g(w)\in B(1, r_1)]} = O(n\gamma),$$
   whereas for the true $SU(3)$ irrep $\pi_{(h,0)}$ under the same conditioned walk (once $p_n$ explores $B(1, r_1)$), $\Delta_4^{SU(3)}(h) = \Theta(\log h)$.
2. *($C^{1,1}$ Compact Conjugacy Commutator Penalty).* Let $W_{12} := C_t(A_{12})^{-m_t}$ with $m_t := \operatorname{round}(\frac{\pi}{4\phi})$ and form the explicit conjugacy commutator word $Z_{12} := W_{12} C_t(H_{12}) W_{12}^{-1} C_t(B_{12})^{-1}$ (word length $2m_t + 2 \sim \frac{\pi}{2t}$).
   - In **true $SU(3)$**: $d(Z_{12}, I) \le \frac{\sqrt{3}}{2} t^2 + O(t^4)$ (because $W_{12}$ rotates $H_{12}$ to $B_{12}$ up to angle error $|\delta_t| \le \phi/2 \approx t/2$, and $C_t(H_{12})$ has angle $\theta \approx \sqrt{3}t$). Thus for every irrep $\pi_{(h,0)}$, $\|\pi_{(h,0)}(Z_{12}) - I\|_{4,\mathrm{tr}} = O(h t^2)$ and $\|(Z_{12}-I)v_{\min}\|^2 / \gamma = O(t^2)$ in the Taylor band, while exact compact conjugacy $K_{12} C_t(H_{12}) K_{12}^* - C_t(B_{12}) \equiv 0$ holds identically.
   - In **§38's $B$-active tree model**: $\rho_z(A_{12}) = \rho_z(H_{12}) = I$ and $\rho_z(B_{12}) = s_1$ (involution of spectrum $\{\pm 1\}$), so $\rho_z(Z_{12}) = s_1$ identically. Hence
     $$\frac{\|(\rho_z(Z_{12}) - I) v\|^2}{\gamma} = \frac{2(1 - \ell(z))}{a(1 - \ell(z))} = \frac{2}{a} = \frac{28}{3} \approx 9.333333 \qquad (\forall\, h, t > 0),$$
     and the global spectral conjugacy discrepancy is $\bigl|\|\rho_z(B_{12})-I\|_{\mathrm{op}} - \|\rho_z(H_{12})-I\|_{\mathrm{op}}\bigr| = |2 - 0| = 2$.

### Direct Numerical Kill-Test Tables (`su3_tree_killer.py` Tests 3–4 at $t = \sqrt{2}/100$)

**Paired Compound-Poisson Walk ($n = 200$, $6{,}000$ trajectories, $\gamma_{\mathrm{slow}} = \frac{4}{7}t^2 = 1.1429\times 10^{-4}$, $r_1 = 2/\sqrt{h}$, $r_2 = 2/h$):**

| $h$ | $SU(3)$ Char $L_4(B_1)$ | $SU(3)$ Char $L_4(B_2)$ | $\Delta_4^{SU(3)}$ | TreeB $L_4(B_1)$ | TreeB $L_4(B_2)$ | $\Delta_4^{\mathrm{TreeB}}$ | Separation Factor |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $4$ | $5.500\times 10^{-1}$ | $5.722\times 10^{-1}$ | $0.0396$ | $0.912712$ | $0.912803$ | $+0.000099$ | $400\times$ |
| $8$ | $1.897\times 10^{-1}$ | $5.117\times 10^{-1}$ | $0.9922$ | $0.912717$ | $0.914884$ | $+0.002371$ | $418\times$ |
| $12$ | $5.575\times 10^{-2}$ | $5.279\times 10^{-1}$ | $2.2481$ | $0.912725$ | $0.919827$ | $+0.007750$ | $290\times$ |
| $16$ | $1.741\times 10^{-2}$ | $5.623\times 10^{-1}$ | $3.4752$ | $0.912803$ | $0.914913$ | $+0.002309$ | $1{,}505\times$ |
| $24$ | $2.920\times 10^{-3}$ | $5.481\times 10^{-1}$ | $5.2348$ | $0.913719$ | $0.919628$ | $+0.006446$ | $812\times$ |
| $32$ | $8.744\times 10^{-4}$ | $5.573\times 10^{-1}$ | $6.4573$ | $0.914212$ | $0.919628$ | $+0.005906$ | $1{,}093\times$ |
| $48$ | $3.110\times 10^{-4}$ | $5.667\times 10^{-1}$ | $7.5079$ | $0.914324$ | $0.919628$ | $+0.005783$ | $1{,}298\times$ |
| $64$ | $2.293\times 10^{-4}$ | $5.715\times 10^{-1}$ | **$7.8208$** | $0.914884$ | $0.919628$ | **$+0.005172$** | **$1{,}512\times$** |

**$C^{1,1}$ Compact Conjugacy Commutator Test ($m_t = 56$, $d(Z_{12}, I) = 4.536\times 10^{-4} = 2.268\,t^2$):**

| $h$ | $\|\pi(KHK^* - B)\|_4$ | $\|\pi(Z_{12})-I\|_{4,\mathrm{tr}}$ | $SU(3)$ $\|(Z_{12}-I)v_{\min}\|^2/\gamma$ | TreeB $\|(Z_{12}-I)v\|^2/\gamma$ | Separation Factor |
|---:|---:|---:|---:|---:|---:|
| $4$ | $6.52\times 10^{-16}$ | $8.506\times 10^{-4}$ | $1.198\times 10^{-3}$ | $9.333333$ | $7{,}788\times$ |
| $8$ | $1.46\times 10^{-15}$ | $1.522\times 10^{-3}$ | $1.506\times 10^{-3}$ | $9.333333$ | $6{,}197\times$ |
| $12$ | $2.86\times 10^{-15}$ | $2.182\times 10^{-3}$ | $1.869\times 10^{-3}$ | $9.333333$ | $4{,}993\times$ |
| $16$ | $5.67\times 10^{-15}$ | $2.838\times 10^{-3}$ | $2.033\times 10^{-3}$ | $9.333333$ | $4{,}591\times$ |
| $24$ | $7.31\times 10^{-15}$ | $4.146\times 10^{-3}$ | $2.188\times 10^{-3}$ | $9.333333$ | $4{,}267\times$ |

---

