# A shifted seam and the sharp transfer doubling bound

**Jason Gray and Nick Etz**

OpenAI Codex assisted with research, proof development and checks. Use the isotropic periodic Wilson integrals and the [separated-field and reconstruction assumptions](Wilson-bridge-gap.md#3-removing-the-periodic-time-boundary-with-separated-fields) throughout. The [OpenAI Wilson construction](https://github.com/yang-mills-group/OpenAI-YM-20261028#the-public-challenge) supplies the indicated continuum input. Keep the actual group, action, Haar convention, coupling and chosen sequence. In all physical statements take the mesh limit first at fixed physical side $L=Ma$, then the chosen volume limit. Constants in the finite pressure estimates do not depend on $G$, $a$, $\beta$ or the number of sites. The infrared smallness needed for a positive mass bound remains open.

## 1. The exact one-direction envelope

Use the notation of [Wilson interfaces §3](Wilson-interfaces.md#3-one-small-defect-suffices-in-four-dimensions). For the transfer in one coordinate at fixed transverse sizes let $p(t)$ be the minus log purity of its normalized eigenvalue weights at period $t$.

**Lemma 1.** For $0\le p(t)\le\log 2$,
$$
 p(2t)\le \Phi(p(t)),\qquad
 \Phi(x)=-\log(1-(e^x-1)^2/2).
$$
This is sharp among positive transfer spectra. After any number of doublings the iterated bound remains sharp.

*Proof.* Write the ordered weights as $w_i$, put $c=\sum w_i^2\ge1/2$ and $x=w_0$. Then $x\ge c$ and $c\le x^2+(1-x)^2$, so $x\ge x_*=(1+\sqrt{2c-1})/2$. By Hölder
$$
 \sum w_i^4\ge x^4+(c-x^2)^3/(1-x)^2 .
$$
For $x_* \le x\le\sqrt c<1$ the derivative of the right side is $4x^3-6xy^2+2y^3$ with $y=(c-x^2)/(1-x)$ between zero and $x$. This is nonnegative. At $x_*$ the two weights $x_*,1-x_*$ attain equality. Divide by $c^2$ to obtain purity at $2t$. The case $c=1$ is immediate. The two-weight law remains such under squaring and renormalization, and $\Phi$ increases. $\square$

The extremal ratio $r=(1-x_*)/x_*$ satisfies $e^{p(t)}-1=2r/(1+r^2)$. Thus at period $2^k t$ the defect is at most $2\log(1+r^{2^k})-\log(1+r^{2^{k+1}})$. Equal leading weights explain the threshold $\log 2$ for contraction using only one purity.

## 2. The homogeneous four-dimensional estimate

Write $\delta=\Delta(n)=16\log\mathcal Z(C_n)-\log\mathcal Z(C_{2n})$. Use the **same** bare coefficient at every size. For $j=0,1,2,3$ start at $Y_0=\delta$ and iterate
$$
       Y_{j+1}=Y_j+2^{-1-j}\Phi(2^jY_j).
$$
Whenever the four arguments are at most $\log 2$ one has
$$
       \Delta(2n)\le16(Y_4-\delta).
$$

Indeed let $B_j$ have $j$ sides $4n$ and the rest $2n$, and $y_j=(2n)^4[f(C_n)-f(B_j)]$ with $f$ pressure per site. Then $y_0=\delta$. Shorten the next side to $n$ and use coordinatewise monotonicity of pressure, giving $p(n)\le2^j y_j$ in this transverse rectangle. Its actual doubling increment is $y_{j+1}-y_j=2^{-1-j}p(2n)$. Lemma 1 and induction give the result.

**Theorem 2.** At each regulator and every integer $n\ge4$,
$$
           \delta\le1/69\quad\Longrightarrow\quad
             \Delta(2n)\le (137/2)\delta^2.                    \tag{1}
$$
The local leading coefficient of the displayed envelope is $60$, since $\Phi(x)=x^2/2+O(x^3)$. We do not claim optimality of the four-axis envelope.

*Certificate.* For $x$ in the tested range majorize $e^x-1$ by $A=x+x^2/(2(1-x/3))$, by the successive factorial ratios. Majorize $\Phi$ by $A^2/(2-A^2)$ using the logarithm series. All the resulting series have nonnegative coefficients. After subtracting $\delta$ the recurrence has no terms below degree two, so the largest ratio to $\delta^2$ is bounded by evaluating this majorant at $1/69$. Rounding each $Y_{j+1}$ upward to the next multiple of $10^{-12}$ gives all four arguments below $1/7$ and a final ratio below $68.12$. [Exact rational replay](checks/check_wilson_shear.py) includes the inequalities.

If $\delta\le\delta_* \le 1/69$ at $n\le R/a$ on each sufficiently fine mesh of each sufficiently large chosen box, put $b=137/2$ and $\gamma=-\log(b\delta_*)>0$ for a positive ceiling. Iteration gives $\Delta(2^k n)\le b^{-1}\exp(-\gamma 2^k)$. For the actual integer side $M$ take $r=2^kn\le M<2r$. At transverse sides $M$ monotonicity gives
$$
 \log Z_M\le p(r)\le\Delta(r)\le b^{-1}\exp[-\gamma L/(2R)]
$$
with $Z_M$ the Perron-normalized trace, exactly as in the [integer side argument](Wilson-interfaces.md#3-one-small-defect-suffices-in-four-dimensions). The [trace theorem](Wilson-bridge-gap.md#3-removing-the-periodic-time-boundary-with-separated-fields) gives a gap at least $\gamma/(2R)$ in every supported component.

**Local swap consequence.** Keep the [original four-family patches](Wilson-patches.md#1-the-estimate-and-the-remaining-measurable-number), with $n=32d$ and transfer period $2d$, transverse sides $n$ or $2n$, and the hypotheses there. The sufficient ceiling on the opposite sign correlation, on each of the four rectangles in mesh limsup, can be raised from $1/4$ to **$0.309$**. Indeed the correlation is $r/(1+r+r^2)+o(1)$ by the patch estimate and Lemma 1, with $r$ the extremal ratio. The premise puts $p<\log 2$ eventually, and $r<31/50$ since the latter value gives more than $0.309$. Four doublings in that direction give
$$
          \Delta(n)\le30(31/50)^{16}<1/69.
$$
This improves the sufficient one-scale test. The correlation bound itself is an infrared estimate, not implied by suppression of mixed faces.

## 3. A single shifted seam on the actual torus

Here is a different test. It avoids the Perron normalization problem and can ignore entire translation-invariant sectors. Use the actual $M^4$ box. Glue its last temporal face to its first after a cyclic shift by $k$ sites along the first spatial axis. Write $\mathcal Z_k$ for this positive integral, including the same plaquettes across the shifted seam. If $U$ is unit spatial translation and $T$ the Perron-normalized time transfer, then
$$
 D_k=1-\mathcal Z_k/\mathcal Z_0
    =1-\operatorname{Re}\operatorname{Tr}(T^M U^k)/Z_M
    =\tfrac12\sum_i \lambda_i^M|1-\chi_i^k|^2/Z_M,            \tag{2}
$$
where $U$ has eigenvalues $\chi_i$ in a simultaneous eigenbasis. This is just gluing. The transfer commutes with translations, and the positive integral makes the trace real. Thus $0\le D_k\le1$. In particular zero-momentum multiplicity contributes nothing to the numerator of the last expression.

For even $M$, $D_{M/2}$ is twice the thermal probability of odd momentum number. At arbitrary parity $D_k$ can be measured for a single selected shift. For a fixed physical length unit $\ell>0$ put
$$
      D_{\min}=\min_{1\le k\le M/2}
                  \frac{D_k}{\min(1,(ak/\ell)^2)} .
$$
One may take the minimum after seeing the regulator. A small value for a single shift suffices.

**Theorem 3 (uniform lower estimate from any supported excitation).** Under the [Wilson momentum assumptions](Wilson-momentum.md#1-a-count-that-can-grow-like-spatial-volume), if any supported component has positive spectrum below $v$, there is a constant $c_v>0$ such that
$$
                      D_{\min}\ge c_v e^{-v L}                 \tag{3}
$$
at all sufficiently large chosen volumes on all sufficiently fine meshes there. Consequently an upper rate $D_{\min}\le\exp(-mL+o(L))$ on compatible regulators excludes $(0,m)$ throughout the support. This criterion permits a mixture of vacua. No translation-difference rate on fixed tests is assumed.

### 3.1 The finite inequality

Take a fixed buffered preparation $F$ with kernel $A$ occupying $s$ steps. In the [thermal measure](Wilson-physical.md#4-test-the-energy-transferred-by-a-word) use weights $w_{ij}=\lambda_i^{M-2s}|A_{ij}|^2/Z_M$ on positive eigenvalues, energies $E_i=-a^{-1}\log\lambda_i$. For an integer $r\ge2$, $2rs<M$, put $\alpha=1-1/r$ and
$$
 B_+ = \operatorname{Tr}\big(T^{M-2rs}(AA^*)^r\big)/Z_M,\qquad
 B_- = \operatorname{Tr}\big(T^{M-2rs}(A^*A)^r\big)/Z_M .
$$
These are ordinary, fixed, separated $2r$-word tests with all buffers retained. For every shift and $u>0$,
$$
 \sum_{E_j-E_i\le u} w_{ij}|\chi_i^k-\chi_j^k|^2
 \le 8( D_k/2)^\alpha
             \left(B_+^{1/r}+e^{Lu}B_-^{1/r}\right).           \tag{4}
$$

Indeed put $h_i=|1-\chi_i^k|^2/4\in[0,1]$. The squared phase difference is bounded by $8(h_i+h_j)$. For the first term sum the row, use $\langle AA^*\rangle_i^r\le\langle(AA^*)^r\rangle_i$ by the scalar spectral measure, and apply Hölder with factors $\lambda_i^M h_i$ and $\lambda_i^{M-2rs}\langle(AA^*)^r\rangle_i$ in powers $\alpha,1/r$. The unused $h_i^{1/r}$ is bounded by one. For the second term replace $\lambda_i^{M-2s}$ by at most $e^{Lu}\lambda_j^{M-2s}$ on the indicated interval. Sum the column and repeat. This is the reason that the loss in the exponential rate can be made arbitrarily small. Each $r$ is fixed before removing either cutoff.

### 3.2 Uniform visibility of a moving displacement

Choose $0<u<v$ still above a supported positive spectral point. Choose a smooth buffered word sum $G$ detecting a compact subinterval of $(0,u)$ with a continuous filter $0\le f\le1$ supported in that interval, by totality. Use $F=(U_{\delta}-1)G$ for a fixed physical spatial shift $\delta>0$, rounded on the lattice. There is no mass on any fixed momentum plane in the positive-energy spectrum by the [boost argument](Wilson-momentum.md#3-a-uniform-four-word-bound). Thus $F$ still detects this interval. The mixed filtered mass $c$ is positive by continuity and full support.

We claim that for any fixed $\ell>0$ the left side of (4) with the additional weight $f(E_j-E_i)$ is bounded below by a positive constant for **all** $\ell\le ak\le L/2$ eventually. Here and below the assertion for all fine meshes is in the iterated sense. It suffices to prove this along sequences testing possible failures, choosing meshes fine enough to have convergence for progressively longer finite lists of fixed moments.

For shifts bounded in physical units pass to a convergent subsequence $ak\to h\ge\ell$. The positive measure weighted by the squared phase difference is the thermal measure of $F-U_{ak}F$ under spatial translation of the preparation. The fixed-compact translated test convergence and [the heat moment proof](Wilson-physical.md#4-test-the-energy-transferred-by-a-word) give limit
$$
      \int\langle F, f(H_\xi)|1-U_h|^2 F\rangle_\xi\,d\nu(\xi)>0 ,
$$
where $|1-U_h|^2=(1-U_h)^*(1-U_h)$. Positivity follows from the same momentum-plane argument. In applying the heat moment proof, extend the filter by zero at zero heat variable. Zero transfer eigenvalues can be retained there for the zeroth moment.

For $ak\to\infty$ we show the mixed phase term in **each fixed heat moment**, including moment zero, tends to zero. It is an ordinary two-word correlation with the relative spatial shift $ak$ and a fixed time displacement. Cut in the first spatial direction. Expand one of the two differences, keeping the other as an actual difference in the gap. Both undifferenced slots have fixed physical widths and buffers. The two free gap lengths $g,l$ in sites satisfy $a\min(g,l)\to\infty$. A displacement by $h$ steps with $ah\to\delta$ replaces the weight $\lambda_i^l\lambda_j^g$ in this direction by the difference with $\lambda_i^{l+h}\lambda_j^{g-h}$, up to orientation. Its absolute value is bounded by
$$
       C\,\frac{h}{\min(g,l)-h}\,
                        (\lambda_i^{g+l}+\lambda_j^{g+l}).
$$
Factor out the larger eigenvalue to power $g+l$ and use $hy\exp[-(\min(g,l)-h)y]$ for the absolute log ratio $y$. Zero eigenvalues give zero. The two slots can have equal width by padding. Cauchy–Schwarz with either remaining weight gives the product of reflected two-slot norms, uniformly bounded because the time displacement is fixed and all reflected tests are separated. The original torus period and normalization have been kept. Thus the phase term vanishes even for a half-period shift and either lattice parity.

The heat moments of the positive difference measure now converge to twice those of $F$. Tightness and passage of moments follow by domination by four times the ordinary thermal measure and the next higher moments. The limiting measure is supported on $[0,1]$ in the heat variable and determined there. The filtered limit is $2c>0$. This proves the claim in both cases. A sequence violating a uniform positive bound would have a subsequence of one of these types.

Choose $r$ large enough that $u/\alpha<v$. Applying (4) gives (3) for all shifts of length at least $\ell$. For a shorter shift choose $b=\lceil\ell/(ak)\rceil$. Then $\ell\le abk\le2\ell$ and $D_{bk}\le b^2D_k$ by (2). For large $L$ this proves the same assertion with a factor $1/4$ for every remaining shift. This finishes Theorem 3.

### 3.3 What the shear removes

The translation-invariant Perron vector gives $D_k\le2(1-1/Z_M)$. The converse cannot hold for general transfer data. Tensor a transfer with arbitrarily many independent positive two-state spectator transfers on which translations act trivially. Their trace factors cancel in (2) while their log trace costs add. This is a diagnostic for the comparison, not a Wilson counterexample.

A small shifted defect has to be proved on the running tori. Weak convergence of ordinary separated insertions only supplies the lower estimate (3). In particular $D_k=o(1)$ with no rate does not yield a mass bound by (4). No unproved uniform density of thermal states, momentum quantization in the continuum, or exclusion of a zero-energy mixture was used.
