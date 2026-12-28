# Three-slab convexity criterion — scoped excerpt, 28 December 2026

**Jason Gray and Nick Etz**. Research draft with Gemini Neon and GPT-6 Luna assistance as credited in the original.

This file preserves verbatim §1 of `Wilson-infrared.md` at Math b673abfb6d, source blob `083e1a458cbf07cbc7ceac3175e48f89d1d88aa9`. The remaining sections are omitted pending review: their extension of the isotropic source construction to anisotropic/shifted/twisted tori has an explicit global-symmetry formalization boundary, and general nonzero center twists need additional centralizer qualifications. This excerpt is a criterion under the Wilson reconstruction and bin-count inputs, not a mass-gap proof.

## 1. Three-slab partition convexity: zero smallness constant and immunity to vacuum degeneracy

Let $\mathcal{Z}(\tau \times L^3)$ denote the unnormalized isotropic periodic Wilson partition function on the four-torus of physical sides $\tau, L, L, L$ ($\tau/a \in \mathbb{Z}$, $M = L/a$) at the same bare coupling $\beta$. Write $T = K / \|K\|_{\mathrm{op}}$ for the Perron-normalized transfer on the spatial three-torus $L^3$, with nonzero eigenvalues $e^{-a E_i}$ ($0 = E_0 \le E_1 \le \cdots$), $f(t) := \log \operatorname{Tr} T^{t/a}$, $Z := \operatorname{Tr} T^M = e^{f(L)}$, and thermal weights $\pi_i := e^{-L E_i} / Z$. For any physical time $1 \le s < L$, define the **two-slab Rényi defect** and the **three-slab convexity defect**:
$$
\begin{split}
 \Phi_L(s) &:= \log \mathcal{Z}(s \times L^3) - \frac{s}{L} \log \mathcal{Z}(L^4)
             = \left(1 - \frac{s}{L}\right) H_{s/L}(\pi), \\
 \Psi_L(s) &:= \log \mathcal{Z}(s \times L^3)
               - \left(2 - \frac{s}{L}\right) \log \mathcal{Z}(L^4)
               + \left(1 - \frac{s}{L}\right) \log \mathcal{Z}(2L \times L^3)
             = \Phi_L(s) - \left(1 - \frac{s}{L}\right) p(L),
\end{split}                                                          \tag{1}
$$
where $p(L) = 2\log\mathcal{Z}(L^4) - \log\mathcal{Z}(2L \times L^3) \ge 0$ is the purity defect of [Wilson interfaces §2](Wilson-interfaces.md#2-a-closed-test-of-transmission) and $H_\alpha(\pi) = (1-\alpha)^{-1}\log\sum_i \pi_i^\alpha$ is the Rényi entropy of order $\alpha = s/L$.

**Theorem 1 (Normalization-free, smallness-free, mixture-proof gap criterion).**
1. **Exact invariances and positivity.** For every finite cutoff and $0 < s < L$, $\Psi_L(s) \ge 0$. Moreover, $\Psi_L(s)$ is **strictly invariant** under both Perron rescaling $K \mapsto c K$ ($c > 0$) and tensoring with an arbitrary degenerate vacuum sector $T \mapsto T \otimes I_D$ ($D \ge 1$, including $D = e^{c L^3}$ non-clustering phase mixtures). It satisfies the exact positive tent-kernel integral identity
   $$
    \Psi_L(s) = \int_s^{2L} K_{s,L}(t)\, f''(t)\, dt, \qquad
    K_{s,L}(t) = \begin{cases} t - s, & s \le t \le L, \\ (1 - s/L)(2L - t), & L \le t \le 2L, \end{cases}   \tag{2}
   $$
   where $f''(t) = \operatorname{Var}_{\pi_t}(H) \ge 0$. Differentiating $\log\mathcal{Z}(\tau \times L^3)$ with respect to $\tau$ also gives the exact finite-$L$ energy-density identity
   $$
    \Psi_L(s) = L^3 \int_s^L \Big(\varepsilon(\tau, L) - \bar{\varepsilon}_{[L, 2L]}(L)\Big)\, d\tau,
    \qquad \varepsilon(\tau, L) := -\frac{1}{L^3}\frac{\partial \log\mathcal{Z}(\tau \times L^3)}{\partial \tau},
    \quad \bar{\varepsilon}_{[L, 2L]}(L) := \frac{1}{L}\int_L^{2L}\varepsilon(\tau, L)\, d\tau . \tag{2a}
   $$
2. **Sharp mass-gap implication.** On the funded Wilson family (with the continuum reconstruction hypotheses of [Wilson bins §1](Wilson-bins.md#1-a-polynomial-upper-bound-on-any-positive-fraction-suffices)), suppose there exist constants $A > 0$ and **any** $B < \infty$ (no smallness required) such that for $s_L = \lceil A \log L \rceil$,
   $$
    \limsup_{L \to \infty} \limsup_{a \downarrow 0} \frac{\Psi_L(s_L)}{\log L} \le B .  \tag{3}
   $$
   Then **every** supported continuum character $\xi$ has physical mass gap
   $$
    m_\xi \ge \frac{3}{A} .                                                              \tag{4}
   $$
   In particular, the stronger bound $\Phi_L(s_L) \le B\log L$ (which uses only sub-periods $s_L < L$) or the finite-$L$ energy-excess integral $L^3\int_{s_L}^L (\varepsilon(\tau, L) - \bar{\varepsilon}_{[L,2L]}(L))\,d\tau \le B\log L$ forces $m_\xi \ge 3/A$ everywhere in the support. (By contrast, the finite-volume pressure $p(\tau, L) = (\tau L^3)^{-1}\log\mathcal{Z}(\tau \times L^3)$ differs from $-\langle T_{11}^E\rangle_{\tau \times L^3}$ by finite-size derivatives, so the infinite-volume formula $L^{-3}\Phi_L(s) \to s\int_s^\infty \tau^{-1}\langle T_{00}^E - T_{11}^E\rangle_{\tau\times\mathbb{R}^3}\,d\tau$ holds only in the fixed-$s$, $L\to\infty$ limit and not at finite $L$.)

**Proof.** Since $\log\mathcal{Z}(t \times L^3) = (t/a)\log\|K\|_{\mathrm{op}} + f(t)$ and $s - (2 - s/L)L + (1 - s/L)(2L) = 0$, the Perron factor cancels identically:
$$
 \Psi_L(s) = f(s) - \left(2 - \frac{s}{L}\right) f(L) + \left(1 - \frac{s}{L}\right) f(2L).
$$
Since $1 - (2 - s/L) + (1 - s/L) = 0$, replacing $T$ by $T \otimes I_D$ adds $\log D$ to $f(t)$ for every $t$ and leaves $\Psi_L(s)$ unchanged. Because $f(t) = \log\sum_i e^{-t E_i}$ is convex on $(0,\infty)$ (by Hölder's inequality) and $L = \frac{L}{2L - s} s + \frac{L - s}{2L - s}(2L)$, convexity gives $\Psi_L(s) \ge 0$. Integrating (2) by parts twice uses $K_{s,L}(s) = K_{s,L}(2L) = 0$, continuity $K_{s,L}(L^-) = L - s = K_{s,L}(L^+)$, and $K'_{s,L}(t) = 1$ on $(s,L)$, $-(1 - s/L)$ on $(L, 2L)$.

To prove (4), define the mean energy drift $\bar{E} := (f(L) - f(2L))/L \ge 0$ (nonnegative since $E_i \ge 0$ makes $f$ nonincreasing), shifted energies $\widetilde{E}_i := E_i - \bar{E}$, and $\tilde{f}(t) := f(t) + t \bar{E} = \log \sum_i e^{-t \widetilde{E}_i}$. Direct substitution gives the two exact identities
$$
 \tilde{f}(2L) = \tilde{f}(L), \qquad \tilde{f}(s) - \tilde{f}(L) = \Psi_L(s).           \tag{5}
$$
For any $E_* > 0$, we bound **both** thermal tails of $\pi_i = e^{-L\widetilde{E}_i - \tilde{f}(L)}$:
* *Upper tail ($\widetilde{E}_i > E_*$):* $e^{-L\widetilde{E}_i} = e^{-(L-s)\widetilde{E}_i} e^{-s\widetilde{E}_i} \le e^{-(L-s)E_*} e^{-s\widetilde{E}_i}$, hence
  $$
   \pi\{\widetilde{E}_i > E_*\} \le e^{-(L-s)E_* + \tilde{f}(s) - \tilde{f}(L)} = e^{-(L-s)E_* + \Psi_L(s)}.  \tag{6}
  $$
* *Lower tail ($\widetilde{E}_i < -E_*$):* Since $-\widetilde{E}_i > E_* > 0$, we have $+L\widetilde{E}_i < -L E_*$ and $e^{-L\widetilde{E}_i} = e^{L\widetilde{E}_i} e^{-2L\widetilde{E}_i} \le e^{-L E_*} e^{-2L\widetilde{E}_i}$; summing and applying $\tilde{f}(2L) = \tilde{f}(L)$ gives
  $$
   \pi\{\widetilde{E}_i < -E_*\} \le e^{-L E_* + \tilde{f}(2L) - \tilde{f}(L)} = e^{-L E_*}.                   \tag{7}
  $$

Now fix $\varepsilon > 0$ and put $B_1 := B + \varepsilon$. By (3), at each sufficiently large $L$ and all sufficiently fine meshes there, $\Psi_L(s_L) \le B_1 \log L$. Set $E_* := \frac{(B_1 + 2)\log L}{L - s_L}$ and take the **single** bounded source bin $B_0 := [\max(0, \bar{E} - E_*),\, \bar{E} + E_*]$ in [Wilson bins §1](Wilson-bins.md#1-a-polynomial-upper-bound-on-any-positive-fraction-suffices). By (6)–(7), the discarded thermal weight satisfies
$$
 \eta = \pi\{E_i \notin B_0\} \le L^{-2} + L^{-(B_1 + 2)} \longrightarrow 0.
$$
Its bin infimum obeys $b_{B_0} \ge \bar{E} - E_*$, so $Z^{-1} e^{-L b_{B_0}} \le e^{-\tilde{f}(L) + L E_*}$. For any fixed $0 < u < v < \infty$, every destination $j \in B_0 + [u, v]$ satisfies $\widetilde{E}_j \le v + E_*$, so Markov's inequality at inverse temperature $s_L$ gives
$$
 d(B_0 + [u, v]) \le \#\{j : \widetilde{E}_j \le v + E_*\} \le e^{s_L(v + E_*) + \tilde{f}(s_L)}.
$$
Multiplying the two bounds and using (5) yields the weighted destination count bound
$$
 R = Z^{-1} e^{-L b_{B_0}} d(B_0 + [u, v])
   \le \exp\!\big(\Psi_L(s_L) + (L + s_L) E_* + s_L v\big)
   \le L^{A v + 2 B_1 + 2 + o(1)}.                                                       \tag{8}
$$
For any fixed $\gamma \in (0, 3)$ and any integer $n \ge 1$ with $\gamma n > A v + 2 B_1 + 2$, we have $R = o(L^{\gamma n})$ in the iterated limit, so [Wilson bins (1)](Wilson-bins.md#1-a-polynomial-upper-bound-on-any-positive-fraction-suffices) gives $\nu\{m_\xi < v/n\} \le \liminf \eta = 0$. Letting $v \to \infty$ along integers with $n(v) = \lfloor (A v + 2 B_1 + 2)/\gamma \rfloor + 1$ sends $v / n(v) \to \gamma / A$, so $\nu\{m_\xi < \gamma / A\} = 0$. Letting $\gamma \uparrow 3$ yields $\nu\{m_\xi < 3/A\} = 0$. Since $\{m_\xi < 3/A\}$ is open in the compact character space (by continuity of $\xi \mapsto \int \phi^2\, d\rho_{\xi, l}$ for compactly supported continuous $\phi$ on $(0, 3/A)$ in [Wilson bins §5](Wilson-bins.md#5-detection-on-one-time-slice) and [Wilson shear field §4](Wilson-shear-field.md#4-passing-the-uncalibrated-ratio-through-the-limits)), full support gives $m_\xi \ge 3/A$ for every supported character $\xi$. $\square$

**Comparison with earlier criteria.** Theorem 1 eliminates the smallness constants $1/1024$ ([Wilson interfaces §3](Wilson-interfaces.md#3-one-small-defect-suffices-in-four-dimensions)) and $1/69$ ([Wilson shear §2](Wilson-shear.md#2-the-homogeneous-four-dimensional-estimate)), eliminates sensitivity to vacuum degeneracy $D(L)$ (which adds $15\log D$ to $\Delta(n)$), uses only three homogeneous periodic partition functions instead of a four-kernel boundary integral, and **doubles** the gap constant of [Wilson shells §4](Wilson-shells.md#4-loss-of-physical-information) from $3/(2A)$ to the sharp $3/A$. The finite-spectrum algebraic core—invariances, convexity $\Psi \ge 0$, upper and lower tail bounds (6)–(7), and the weighted bin count inequality (8)—is formalized in [WilsonInfrared.lean](checks/WilsonInfrared.lean).

