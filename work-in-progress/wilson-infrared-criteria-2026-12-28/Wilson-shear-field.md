# A fixed polynomial of Wilson links detects all low masses

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the proof and source tracing. The shear here is a **local stress component**. [Wilson shear](Wilson-shear.md) uses a spatial shift at a periodic seam.

## 1. The observable

Fix one funded family of [OpenAI's Wilson construction][run] and its degree-four [section][section]. Number the time axis $0$ and the spatial axes $1,2,3$. For a radial-gauge jet let $F_{ij}$ be the antisymmetric color array given by its linear term. The conventional factor relating this array to curvature will cancel. Form the real polynomial
$$
 v=\langle F_{02},F_{12}\rangle+\langle F_{03},F_{13}\rangle
$$
using the invariant color metric. Write $\mathbf v$ for its coordinates in the degree-four label frame. Define the raw test
$$
                         B(U)=\mathrm{section}_4(\mathbf v)(U).       \tag{1}
$$
This is a fixed polynomial in the link matrices and their conjugates on the section's stencil, translated to the desired site. It is bounded, gauge invariant, real, and odd under time reflection or reflection of axis 1 about that site. Its mean vanishes at every cutoff with the stencil embedded. The [choice of section][choice] is the one used by the construction. We make no identification of (1) with a freely chosen discretization of the curvature product.

Let $a=a_N$ be the spacing and $L$ the physical period. Use the original homogeneous $M^4$ law of the family, $M=L/a$. At any fixed positive integer $t$ measure
$$
                P_{N,L}(t)=-\mathbb E[B(0)B((t/a)e_0)] .
$$
The minus sign is essential. The integer displacement is available on the prescribed schedule. In limits below $L$ follows the given period sequence, with mesh removal at each fixed period.

**Theorem 1.** Suppose at least one character has positive-energy states. Then the iterated limits
$$
 R(t)=\lim_{L\to\infty}\lim_{N\to\infty}
                  \frac{P_{N,L}(t)}{P_{N,L}(1)}
$$
exist and $R(t)=\int_{[0,\infty)}e^{-(t-1)E}\,d\pi(E)$ for a probability $\pi$ with $\pi(\{0\})=0$. Write $\mathfrak m=\inf_\xi m_\xi$ over **all** characters of this resolution, including the selected one. Then
$$
 \mathfrak m\ \le\ -\lim_{t\to\infty}t^{-1}\log R(t)
                  \ \le\ 2\mathfrak m .                             \tag{2}
$$
The middle term uses neither a running field multiplier nor a vacuum subtraction. If no character has positive-energy states, there is no spectrum to exclude. All conclusions about a physical field theory retain the nontriviality and short-distance hypotheses of the same construction. The positivity of the middle term remains open.

## 2. The shear line before and after calibration

In the [reference label space][label] the order-$j$ jet variables have [weight $j+2$][weight]. By the [radial constraint][radial] the $j=0$ variables are exactly a color-valued alternating two-form, since $\sum_i z_i A_i(z)=0$ at every $z$ for a linear potential is the vanishing of its symmetric part. The higher radial jet spaces are color tensored with ordinary real tensor subspaces cut out by scalar linear equations.

The [nonabelian simple Lie algebra][simple] has no adjoint-invariant linear functional and its invariant bilinear forms are multiples of the metric, also after complexification. Identify a form with an endomorphism commuting with all adjoint maps using the invariant metric. Its real symmetric part has ideal eigenspaces and is scalar. For a skew part $D$, $\mathrm{ad}(Dx)=D\,\mathrm{ad}(x)$ by commutation and antisymmetry of the bracket. The right side is symmetric as a product of commuting skew maps, the left side skew. The center vanishes so $D=0$. Apply this argument to real and imaginary parts. Invariance under the group implies this infinitesimal invariance.

Thus through weight four only the constant and quadratic color pairings of two alternating components occur. All [axis signs and permutations][signed] act by the ordinary tensor rule on this array, using the [inverse change of variables][action] for polynomials. The sign character $\epsilon_0\epsilon_1$ forces the two factors to share a third index $j\in\{2,3\}$ and to use indices $0,1$ once each. There are just two pairings. Invariance under interchange of axes $2,3$ makes their coefficients equal. This space is precisely the line through $v$, of bidegree $(4,2)$.

The [reference frame][frame] and [its signed action][scaled] give this description before passing to physical fields. The quotient map intertwines signs and permutations by [the induced mirror][mirror] and the [rotation laws][rotation]. The Euclidean tensor entry $T_{01}$ in the quotient has exactly these symmetries. Average any lift over the sign character and then the interchange, and take its real part. Thus $T_{01}=c[v]$ with fixed real $c$, where $[v]$ denotes the image. This does not require choosing representatives equivariantly on the whole quotient.

The actual [terminal map][terminal] at degree four is a real-form preserving linear equivalence commuting with every signed permutation. Its inverse sends $\mathbf v$ to $b_{N,L}\mathbf v$ with a **nonzero real** scalar. The grade factor on this line is exactly the inverse threshold squared by [scaled_pure][scaled]. Hence the [literal microscopic insertion][initial] is
$$
                  \mathcal O_{N,L}(\mathbf v)
                   =a^{-4}\theta_N^{-2} b_{N,L} B,                 \tag{3}
$$
where $\theta_N$ is the construction's positive threshold. No estimate of $b_{N,L}$ is required. This equality uses the same polynomial at both insertions.

## 3. The spatial charge detects energy

In each character take $A=iT_{01}$ in the real-time convention of [the Minkowski stress][mink]. Its vacuum mean vanishes by the spatial reflection. Let $m_A$ be the vacuum threshold of this field. We claim
$$
                             m_\xi\le m_A\le 2m_\xi .               \tag{4}
$$
For $0<M_0\le m_A$ use the [asymmetric support lemma](Wilson-stress.md#2-an-asymmetric-gap-for-a-causal-commutator) with $M_0$ and any packet below $M_0/2$ as there. The spatial translation commutator for the charge $iT_{01}$ is a nonzero fixed factor times the derivative in spatial direction 1 by [the exact charge rule][force] or [the shell proof](Wilson-stress.md#3-from-the-euclidean-translation-shell-to-a-local-wightman-charge). The same compact cutoff and Schwartz tail argument as in [the energy proof](Wilson-stress.md#4-proof-of-theorem-1) gives $P_1\psi=0$ on every such packet. Take the other spatial axes as well, with the same threshold by spatial rotation covariance. Thus every spectral point of energy strictly between zero and $M_0/2$ would have to be at spatial momentum zero. Any sufficiently small nonzero boost of such a point stays in the interval and has nonzero spatial momentum. Joint spectral support is Lorentz invariant in the [reconstructed theory][every], a contradiction. This proves (4), the first inequality following from vacuum uniqueness. In particular if $c=0$ then every character has empty positive spectrum.

## 4. Passing the uncalibrated ratio through the limits

For the table at each character and in the mixture, write $C_v(t)$ for the negative two-point value at separation $(t,\mathbf0)$ with label $\mathbf v$. This is a reflected Gram because the adjoint includes time reflection. For $t\ge1$ it is the heat correlation at time $t-1$ of the point vector at time $1/2$. By the [vacuum Fourier measure argument](Wilson-stress.md#5-a-scalar-test-in-the-unselected-wilson-law), applied to the Minkowski Hermitian $iT_{01}$, the character measure of $c^2 C_v$ has no zero atom and has bottom $m_A$ in energy. Here $c\ne0$ by the hypothesis of Theorem 1. Its total mass is positive in at least one character.

Pass to the variable $x=e^{-E}\in[0,1]$. For each continuous test in $x$ the value for $C_v$ is continuous in the character and the unselected value is its average, first for powers by [whole-word disintegration][bary], then by uniform approximation, since the masses are continuous and bounded on the compact character space. This identifies the mixed measure as the average also on Borel sets. In particular the mixed measure has no zero-energy atom, and its total mass is strictly positive by full support. Its energy bottom is $\inf_\xi m_{A,\xi}$ by testing open intervals with continuous nonnegative functions. This last identity counts characters of zero individual probability as well.

Apply the [actual full-mesh and period convergence](Wilson-stress.md#51-actual-cutoff-values-including-spatial-ties) to the squared prefactor of (3) times $P_{N,L}(t)$ at each fixed $t$. At $t=1$ the limiting value is positive, hence at all sufficiently late periods the inner limit is positive and the denominator is nonzero eventually on that mesh sequence. The identical prefactors cancel before taking either limit. Normalize the mixed measure by its mass to obtain $\pi$. The elementary Laplace principle gives (2) from (4).

## 5. An exact longitudinal momentum weight on the original lattice

Keep the hypothesis of Theorem 1. Rotate (1) by spatial permutations to obtain $B_i$ for $i=1,2,3$. They have the same $b_{N,L}$ in (3) and the same $c$ in $T_{0i}=c[v_i]$. In a symmetric slot of $w$ steps with equal buffers and $aw\to1$, insert the raw polynomial
$$
                    \sum_i q_i B_i/|q|
$$
at its center. Denote the resulting transfer operator by $A(q)$. For spatial momentum $q\ne0$ on the torus grid and a bounded continuous test $h$ on $[0,\infty)$ put
$$
 W_{N,L}(q,h)=
 \frac{\displaystyle\sum_{i,j:\ p_j-p_i=q}
      \lambda_i^{M-2w}|A(q)_{ij}|^2 h((\lambda_j/\lambda_i)^H)}
      {\displaystyle\sum_{i,j}\lambda_i^{M-2w}|A(q)_{ij}|^2},
               \qquad aH\to1 .                                    \tag{5}
$$
Here $i,j$ index the simultaneous transfer and spatial translation basis of [Wilson matching §4](Wilson-matching.md#4-local-convergence-on-the-momentum-grid), and we omit sources of eigenvalue zero. The denominator is independent of $q$ even at finite cutoff. The three diagonal Grams agree by spatial permutations and the off-diagonal ones vanish by sign flips. Normalize by the two-point value with **all** momentum differences in the denominator.

**Theorem 2.** Write $E_q(s)=\sqrt{s+|q|^2}$ and use the positive measure $\rho$ of [the energy density theorem](Wilson-stress.md#6-the-exact-energy-density-in-the-unselected-law). Uniformly on grid points of any compact set disjoint from the coordinate planes, with actual mesh limits followed by the period limit,
$$
 L^3 W_{N,L}(q,h)\ \longrightarrow\
 \frac{2\pi^2 |q|^2}{c^2 C_v(1)}
        \int E_q(s)e^{-E_q(s)}h(e^{-E_q(s)})\,\rho(ds).               \tag{6}
$$
Here $C_v$ is the unselected reflected Gram of §4. In particular the limiting full destination weight for $h=1$ is $O(|q|^2)$ at small momentum in this normalization by $L^3$. The null atom alone contributes order $|q|^3$.

**Proof.** For Euclidean labels set $G_{ij}(t,x)=-\langle T_{0i}(0)T_{0j}(t,x)\rangle$. Conservation at each endpoint gives
$$
                 \partial_t^2 F=-\sum_{ij}\partial_i\partial_j G_{ij}
$$
for the time-time correlation $F$. The sign agrees with the adjoint of the odd slot. In spatial Fourier coordinates, away from $q=0$, contraction of $\widehat G$ with $q_i q_j/|q|^2$ thus multiplies the time-time spectral weight by $E_q(s)^2/|q|^2$. This is a distributional identity with smooth right side there by (6) of the energy density theorem. More explicitly one may Fourier transform after the product of finite differences in [the individual-momentum proof](Wilson-stress.md#71-uniform-limits-at-individual-lattice-momenta). Each entry is then integrable by the same reflected-slot argument, using polarization. The Fourier transforms after division by the nonzero difference factor are continuous locally off the planes. Hence the contraction gives the claimed function pointwise. The same proof with arbitrary real time increments gives the inner limits, and the integer moments give the uniform outer limit for each bounded continuous $h$. The common conversion factor squared from (3) times $c^2$ cancels between numerator and denominator, the latter divided by the partition function and converted tending to $c^2 C_v(1)>0$. This proves (6). Polynomial growth of $\rho$ gives the small-momentum assertion by domination. $\square$

**A weighted count including the light cone.** Fix $M_0>0$ and a nonnegative continuous $\psi$ on $[0,\infty)$ positive exactly on $[0,M_0^2)$. For $\kappa>0$ take $h_\kappa(e^{-E})=\psi(E^2-\kappa^2)/E$ for $E\ge\kappa$, interpolate continuously to zero at $E=\kappa/2$, and set the filter to zero above that heat value and at heat zero. Take any unit vector $\omega$ off the coordinate planes and grid points $q_L\to\kappa\omega$. Then
$$
 \lim_{\kappa\downarrow0}\lim_{L\to\infty}\lim_{N\to\infty}
    \frac{L^3}{\kappa^2}W_{N,L}(q_L,h_\kappa)
      = \frac{2\pi^2}{c^2 C_v(1)}\int e^{-\sqrt s}\psi(s)\,\rho(ds).  \tag{7}
$$
In fact already at fixed $\kappa$ the inner two limits give this formula with $e^{-\sqrt{s+\kappa^2}}$ in the integral. Thus the left side is finite unconditionally and **zero exactly when** $\inf\operatorname{supp}\rho\ge M_0^2$. The latter would give physical gap at least $M_0/2$ in every character. Removing $1/E$ from this filter can miss a null atom in the final small-momentum limit.

The open estimate is a little-$o$ improvement on the $O(\kappa^2)$ bound for this particular low-energy count, or vanishing of the limiting coefficient at one fixed nonzero momentum. This is a sum of squared matrix elements with their thermal weights. The argument does not estimate the multiplicity of invisible destination states, allow a discontinuity at a possible mass atom or cover the first nonzero torus momentum tending to zero with $L$.

[run]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L50-L66
[section]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Local.lean#L92-L155
[choice]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/FOUNDATIONS/Primary.lean#L96-L106
[label]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Polynomial.lean#L100-L117
[weight]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Polynomial.lean#L43-L60
[radial]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Jet.lean#L18-L40
[simple]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Lie.lean#L178-L183
[signed]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Space/Index.lean#L23-L56
[action]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Action.lean#L78-L103
[frame]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Basis.lean#L50-L59
[scaled]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Reference.lean#L58-L90
[mirror]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Null.lean#L136-L169
[rotation]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Stress.lean#L28-L73
[terminal]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L109-L115
[initial]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L72-L89
[mink]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Tensor.lean#L19-L42
[force]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Implement.lean#L56-L93
[every]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L51-L79
[bary]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L64-L116
