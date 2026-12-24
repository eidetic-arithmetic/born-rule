# Correction notice — Paper 23, Theorem 5.4(iv)

December 23, 2026. This concerns the work-in-progress manuscript *Quantum Gravity from Finite-Capacity Local Arithmetic*, not the separate Born probability theorem. The public PDF, TeX, Lean source and historical release remain unchanged pending the corrected edition.

**The mass-to-seesaw inference in Theorem 5.4(iv) is withdrawn.** In the manuscript's own positive-variable conventions, write $L=\Lambda\ell_P^2$, $x=\Lambda_{\mathrm{IR}}/M_P$, $R_H^2=3/\Lambda$, $G_4=\ell_P^2=M_P^{-2}$, and $N=3\pi/(2L)$. Then the stated horizon mass inequality is equivalent to

$$
\frac{4\pi}{3}R_H^3\Lambda_{\mathrm{IR}}^4\le\frac{R_H}{2G_4}
\quad\Longleftrightarrow\quad
\frac{4\pi}{\Lambda}\Lambda_{\mathrm{IR}}^4\le\frac{M_P^2}{2}
\quad\Longleftrightarrow\quad
L\ge 8\pi x^4
\quad\Longleftrightarrow\quad
N\le\frac{3}{16}x^{-4}.
$$

The directions and constants in the printed pair are incorrect. For instance, $x=1/2$, $N=3$, $L=\pi/2$ saturate the stated mass inequality but fail the printed capacity lower bound $N\ge9$. Conversely, $N=9$, $L=\pi/6$ saturate the printed pair but fail the mass inequality. For the article's chosen benchmark values $M_P=1.22089\times10^{19}$ GeV, $v=246.22$ GeV, $M_{\mathrm{GUT}}=2\times10^{16}$ GeV and $\Lambda_{\mathrm{IR}}=v^2/M_{\mathrm{GUT}}$, the corrected **thresholds** are approximately $N\le4.93447\times10^{121}$ and $L\ge9.54993\times10^{-122}$. They are bounds conditional on the mass inequality, not predictions of the actual parameters. The article's quoted observed value $2.89\times10^{-122}$ is below that conditional lower threshold; the original benchmark agreement cannot be inferred.

The formal statement `vacuum_decoupling_and_exponential_cosmological_hierarchy` assumes the printed CKN pair as an algebraic comparison rather than deriving it from the mass inequality. A check of that implication therefore does not verify the physical mass-to-seesaw inference. The separate null contraction and inverse-capacity identity in (i)–(ii), and the single-hadron size comparison in (iii) with its own hypotheses, are not withdrawn by this algebraic correction. Any combined interval must satisfy both bounds. This notice does not identify a physical vacuum or independently verify the model assumptions.

The current public Lean reproduction command also refers to omitted private MathOS dependencies and paths. The archived formal source is retained; a clean public-only replay and restoration of the missing graph reconstruction steps in Theorem 2.8 remain release requirements.
