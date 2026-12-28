# How many states can one Wilson measurement reach?

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the proof and checks. Use the original homogeneous regulator, the [funded construction and character hypotheses](Wilson-bins.md), the extraction there, and the same order of limits. This test counts a space of measured outputs. It can discard states with exactly the right energy and momentum, even states in the same symmetry sector.

## 1. A single operation on the original transfer

Fix $0<u<v$, an integer $n\ge1$, and a real smooth function $\psi$ supported on $[u/n,v/n]$ and strictly positive in its interior. Choose it once, independently of the mesh and period. Let $a$ be the mesh, $L$ the physical period, $M=L/a$, $T$ time transfer in Perron units, $H=-a^{-1}\log T$ on the positive spectrum, $K^s=e^{-sH}$. Use an orthonormal eigenbasis with energies $E_i$, $Z=\operatorname{Tr}K^L$, $\pi_i=e^{-LE_i}/Z$.

Place $i$ times the [calibrated shear label](Wilson-shear-field.md#2-the-shear-line-before-and-after-calibration) at spatial position $y\in(\mathbb Z/L\mathbb Z)^3$ in **physical** units, in the center of a slot of physical width two. Its transfer matrix $A_y$ includes both buffers. The factor $i=\sqrt{-1}$ makes the insertion self-adjoint under reflected conjugation. Use the following matrix, with output index first,
$$
 B_y(j,i)=e^{E_i+E_j}(A_y^*)_{ji},\qquad
 C_y(j,i)=\psi(E_j-E_i)B_y(j,i),\qquad
 U_{\mathbf y}=C_{y_n}\cdots C_{y_1}.                              \tag{1}
$$
Use $B$ only as entries with the indicated buffers restored in estimates. Each $C_y$ maps the algebraic span of eigenvectors to itself by finite spectral cuts. For **exact ranks** drop the calibration and use just the [fixed stencil polynomial](Wilson-shear-field.md#1-the-observable). The change is multiplication by a nonzero scalar on the regulator.

Split any retained subset of the source basis into disjoint finite lists $I$, put $b_I=\min_{i\in I}E_i$, and write $\eta$ for the discarded thermal probability. Lists may overlap in energy. Define
$$
 \begin{split}
 V_I&=\operatorname{span}\{U_{\mathbf y}e_i:i\in I,\ \mathbf y
                \text{ any ordered tuple of distinct positions}\},\\
 R_\psi&=Z^{-1}\sum_I e^{-Lb_I}\dim V_I .
 \end{split}                                                       \tag{2}
$$
One may further restrict the tuples to a given set by the error rule in §2. A space can mix energies coherently. No closure under further measurements, time evolution or spectral projections is required.

**Theorem 1.** For each fixed $0<\gamma<3$,
$$
 R_\psi=o(L^{\gamma n})\quad\Longrightarrow\quad
 \liminf\eta\ \ge\ \nu\{m_\xi<v/(2n)\}.                           \tag{3}
$$
Here $\nu$ is the original character measure and $m_\xi$ is the bottom of the positive physical spectrum, with empty infimum $+\infty$. Use mesh upper limits then the period limit in the premise, and consecutive lower limits in the conclusion. Compatible subsequences suffice.

For ordinary energy bins the count is bounded above by the [full destination count](Wilson-bins.md#1-a-polynomial-upper-bound-on-any-positive-fraction-suffices), since the total transfer lies in $[u,v]$. There is a second, **unconditional** bound. With individual sources the count is at most $L^{3n}$, just by counting words. Thus under gaplessness almost everywhere, on every fixed positive retained fraction, the logarithmic exponent for the best count is exactly $3n$, even allowing coherent approximations as below. One fixed power saving at one order on a positive fraction would give gapped characters. Obtaining such a saving for the Wilson law remains open.

## 2. Stable compression and the fourth moment

For each $I$ allow an arbitrary orthogonal projection $Q_I$ of finite rank, and replace $\dim V_I$ in (2) by $\operatorname{rank}Q_I$. For every fixed $\delta>0$ require
$$
 L^{-3n}\sum_{\mathbf y:\ \min_{j<k}d(y_j,y_k)>\delta L}
       \sum_I\sum_{i\in I}\pi_i
       \|(1-Q_I)U_{\mathbf y}e_i\|^2=o(1).                         \tag{4}
$$
Use torus distance and all positions when $n=1$. This error uses the calibrated insertion. Exact ranges in (2) have zero error. The same conclusion (3) holds.

Take the $n$ distinct ordered cubes out of $N$ fixed cubes in [Wilson polynomial §3](Wilson-polynomial.md#3-preparations-and-a-dyadic-subdivision-at-the-original-period), and sample independent uniform positions inside them. For each choice the error averaged this way tends to zero, by (4) with a sufficiently small fixed $\delta$ and a constant density loss depending only on $N,n$. Use one shear at each center. Denote by $A_{\mathbf y}^P$ the width-two symmetric preparation of [Wilson bins §§3–6](Wilson-bins.md#3-the-fourth-moment-and-a-convexity-lemma), with differential polynomial
$$
      P(X)D_n(X),\qquad
 D_n(X)=\prod_{\varnothing\ne J\subseteq[1,n]}
                \left(\sum_{j\in J}X_j\right)^h.
$$
Adjust signs so a time derivative in the output amplitude multiplies by the corresponding positive energy increment in the limit. Set $F_{\mathbf y}^P=(A_{\mathbf y}^P)^*e^{2H}$ on the algebraic source domain. The norm to be used for amplitudes is
$$
             \|F\|_\pi^2=\sum_i\pi_i\|Fe_i\|^2 .
$$
The [fourth moment bound (3)](Wilson-bins.md#3-the-fourth-moment-and-a-convexity-lemma) with $h$ sufficiently large gives, for each fixed $P$,
$$
  \mathbb E_{\mathbf y}\sum_I\sum_{i\in I}\pi_i
        \|Q_I F_{\mathbf y}^P e_i\|^2
       \le\sqrt{R_\psi\, g_n(2)},\qquad
        \limsup_{a\downarrow0}g_n(2)\le C_{P,N} L^{-\gamma n}.       \tag{5}
$$
Indeed the proof of [Wilson count (1)](Wilson-count.md#1-count-the-destination-states-once-per-source-bin) applies verbatim with the projections onto the lists as sources. For any positive destination matrix $S_I$ there, $\operatorname{Tr}Q_I S_I\le\sqrt{\operatorname{rank}Q_I\operatorname{Tr}S_I^2}$. The source expansion only uses $E_i,E_\ell\ge b_I$ on the list, and sums the nonnegative terms over disjoint pairs of indices. The $Q_I$ need neither commute with $H$ nor have mutually orthogonal ranges. This is where a rank count can replace a state count.

The point of the proof is that (5) is needed only for the **unfiltered** preparation. Inserting sharp restrictions on intermediate states in that fourth moment would invalidate the argument through coincident times. We instead prove a two-copy identity for the filtered product.

## 3. Resolving each jump before making the next one

Fix the ordered cubes and a joint limit $\Gamma_N$ of [Wilson polynomial (6)](Wilson-polynomial.md#4-which-phases-can-occupy-distant-cubes). Denote by $\rho_\xi$ the energy measure of the one shear vector at Euclidean time one in that character. In particular $\int e^E\,d\rho_\xi$ is bounded uniformly by the time-$1/2$ norm. For $n$ selected cubes put $d\mu_{\boldsymbol\xi}=\prod_{k=1}^n d\rho_{\xi_k}(x_k)$ with the indices in their chosen order. Define $\phi(x)=e^x\psi(x)$.

**Two-copy identity.** In this joint limit,
$$
 \lim \mathbb E_{\mathbf y}\|F_{\mathbf y}^P-U_{\mathbf y}\|_\pi^2
  =\int d\Gamma_N
       \int\left| P(x)D_n(x)-\prod_k\phi(x_k)\right|^2
                  d\mu_{\boldsymbol\xi}(x).                         \tag{6}
$$
The identity follows from the buffers. In particular it does not treat partial spectral sums along a path as positive measures.

**Proof.** For $2>\operatorname{Re}z_1>\cdots>\operatorname{Re}z_n>0$ use the amplitude
$$
 W_{\mathbf y}(z)=K^{z_n}B_{y_n}K^{z_{n-1}-z_n}\cdots
                   K^{z_1-z_2}B_{y_1}K^{-z_1}.                    \tag{7}
$$
Thus each increment $\omega_j=E_{i_j}-E_{i_{j-1}}$ gets the factor $e^{-z_j\omega_j}$. Multiplication on the right by $K^{L/2}/\sqrt Z$ gives its thermal Hilbert–Schmidt representative. For real parts in a compact subchamber these representatives are bounded uniformly in **all** imaginary parts, positions, large periods and sufficiently fine meshes. Choose a fixed schedule side $s$ smaller than all available margins. Give each $B$ a buffer $s/2$ on each side. Its normalized Schatten norm with exponent $L/s$ is bounded by [Wilson bins (2)](Wilson-bins.md#2-prices-at-a-fixed-small-physical-separation). Each leftover real heat length $r$ has norm $Z^{r/L}$ in exponent $L/r$. Imaginary powers are unitary on the positive spectrum. The allocated widths sum to $L/2$ so Schatten Hölder gives the claim. This also proves holomorphy on each such subchamber for fine enough mesh, by leaving spare positive powers, or by spectral truncation with the spare powers. All half widths refer to centers as in that estimate.

For real arguments approximated by grid points the averaged Gram of two such representatives is the Euclidean array with two observations per center and separations $z_j+z'_j$ there. Its limit by the joint character law is the Gram in $d\Gamma_N\,d\mu_{\boldsymbol\xi}$ of
$$
                 f_z(x)=\prod_j e^{(1-z_j)x_j}.
$$
The same identity holds at complex arguments. Use normal families in the two sets of independent variables (conjugating the first), with the preceding uniform bound. Grid approximations give the real values by interior equicontinuity. Uniqueness follows one variable at a time. On the right the two-point Laplace transforms are holomorphic at every strictly positive real separation by the norms at positive times. One can equivalently take consecutive cluster points first on compact subsets and then on increasing chambers. No claim of uniform convergence as the real gaps vanish is used.

Fix strict real times $r_j$ in (7). Integrate $z_j=r_j+it_j$ against the integrable Fourier density $k_j(t_j)$ defined by
$$
          \int_{\mathbb R} k_j(t)e^{-it\omega}\,dt
                         =e^{r_j\omega}\psi(\omega).
$$
The result is exactly $U_{\mathbf y}$ in the thermal norm. To see this truncate all energy indices first. The multiplier at each step is exactly $\psi(\omega_j)$. At fixed regulator truncations converge in the buffered norm in (7) by the spare powers and the bound above, also with spectral cuts inserted. For any fixed source the surviving finite sum stabilizes by compact spectral support. On the limiting Gram side the multiplier is $\phi(x_j)$, including the time-one normalization. Dominated convergence applies even with both branches integrated.

For the other amplitude in (6), first take derivatives $P(-\partial)D_n(-\partial)$ at strict real times near one. The Gram formula differentiates there by holomorphy. Equivalently use fixed physical differences followed by their small-step limit. These derivatives converge to the co-timed preparation in the iterated mean square as the times go to one. Indeed the squared error uses only Euclidean Grams with the two halves a fixed distance apart. Within each half the centers are macroscopically separated. All the differentiated real kernels have uniform next-derivative bounds through the ties by [Wilson bins §2](Wilson-bins.md#2-prices-at-a-fixed-small-physical-separation). Real grid differences at displaced centers and at the tie have the same limiting derivatives as the displacement tends to zero, by telescoping there, with the mesh limit taken first. At strict times the grid differences agree in the limit with the derivatives of (7) by interior Cauchy estimates. On the character side the differentiated $f_z$ tend in mean square to $P D_n$ by the exponential moment. This proves (6), including the mixed term by Cauchy–Schwarz.

## 4. From the measured space to the physical Hamiltonian

Scale $\psi$ by a fixed positive constant so $b(\xi)=\int\phi^2\,d\rho_\xi\le1$ for every character. For every $\epsilon>0$ choose $P$ so the square root of the inner integral in (6) is at most $\epsilon$ for **every** tuple of characters. Apply the [weighted polynomial approximation in Wilson bins §6](Wilson-bins.md#6-spectral-weight-on-retained-sources) to $\prod_j\phi(x_j)/D_n(x)$ with zero extension near the faces. This choice is independent of $N$. Under the premise in (3), (4)–(6) and the triangle inequality give
$$
   \limsup \sum_{i\ {\rm retained}}\pi_i w_i\le\epsilon^2,\qquad
       w_i=\mathbb E_{\mathbf y}\|F_{\mathbf y}^P e_i\|^2 ,
$$
also averaging over the ordered choice of cubes. In fact the projected part tends to zero by (5) and the complementary part is within $\epsilon$ in norm of a vector tending to zero by (4).

For clarity the step back to character probabilities uses only $F^P$. For fixed even $p$ apply [the consecutive-slot inequality (8)](Wilson-polynomial.md#5-a-row-estimate-without-a-phase-concentration-hypothesis) to $w_i$. In physical units the centered matrix there is $\mathbb E A_{\mathbf y}^P(A_{\mathbf y}^P)^*-K^4$, with free exterior length $L-4p$. Repeated cubes cost $O_{p,P,n}(1/N)$ by the internal buffers. For distinct cubes use the joint law and the differentiated two-point formula of §3 at co-time for each pair. Replacing its squared norm by $\prod b(\xi_j)$ costs $O_{p,n}(\epsilon)$ for $\epsilon\le1$. Replacing sampling without replacement by independent sampling has cost $O_{p,n}(1/N)$. Since $(1-w)^p\ge1-pw$ on $w\ge0$, this yields
$$
 \limsup(1-\eta)\le p\epsilon^2+
   \int(1-X^n)^p\,d\Gamma_N+O_{p,n}(\epsilon)+O_{p,P,n}(1/N),
 \qquad X=N^{-1}\sum_{j=1}^N b(\xi_j).
$$
For $0<c,\alpha<1$ the integral is at most
$\nu\{b<c\}/(1-\alpha)+(1-(c\alpha)^n)^p$, since $X<c\alpha$ requires a fraction at least $1-\alpha$ below $c$. Send $N$ to infinity first in the bound, then $\epsilon$ to zero, $p$ to infinity, and $c,\alpha$ to zero. The marginals are unchanged through all cluster points. Hence $\limsup(1-\eta)\le\nu\{b=0\}$.

**Why one component sees the whole interval.** If $m_\xi<v/(2n)$, [the spatial charge bound](Wilson-shear-field.md#3-the-spatial-charge-detects-energy) gives a nonzero spectral point for this shear at energy strictly between zero and $v/n$. The case of a zero shear calibration in the continuum has no such physical spectrum, by that same bound. Choose a joint support point of the positive two-point measure at such energy. A one-parameter boost in a suitable direction sends a small compact neighborhood $D$ of that point into $u/n<E<v/n$ on an open rapidity interval. If the component had no measure in the target band, its measure of the boosted $D$ would vanish throughout that interval. By Lorentz covariance this number is a matrix coefficient of the finite tensor transformation applied on both sides of the stress spectral measure of $D$. It is real analytic in rapidity and is positive at zero. This is impossible. The time-one multiplier is strictly positive there, so $b(\xi)>0$. This proves (3).

## 5. An exact leading entropy, including the part beyond momentum

Fix just **one** ordered choice of $n$ cubes as in §2. For each source form the output density and its mass
$$
  D_i=\mathbb E_{\mathbf y}
         |U_{\mathbf y}e_i\rangle\langle U_{\mathbf y}e_i|,
   \qquad t_i=\operatorname{Tr}D_i,\qquad W=\sum_i\pi_i t_i.
$$
Write $S(\rho)=-\operatorname{Tr}\rho\log\rho$ for a density of trace one. Terms with $t_i=0$ count as zero. Then **unconditionally** on the Wilson family,
$$
 \sum_i\pi_i t_i\,S(D_i/t_i)
            = 3n W\log L+o(\log L).                               \tag{8}
$$
In any joint limit, $W$ tends to $\int\prod_{k=1}^n b(\xi_k)\,d\Gamma_N$ by §3. Here use the scale of $\psi$ in (1) throughout. If $m_\xi<v/(2n)$ almost everywhere, $\liminf W>0$. Indeed choose $c>0$ with $\nu\{b<c\}<1/(2n)$ and apply the union bound. Thus even **given the input state**, the outputs of the same operation carry asymptotically the maximum leading entropy allowed by the number of placements.

To prove (8), fix $0<\theta<3$ and $k=\lfloor L^{\theta n}\rfloor$. Uniformly in projections $Q_i$ of rank $\le k$,
$$
                      \sum_i\pi_i\operatorname{Tr}Q_iD_i=o(1).      \tag{9}
$$
Indeed use singleton lists in (5) with $\theta<\gamma<3$, giving $R_\psi\le k$. Approximate $U$ by $F^P$ in (6) to arbitrary accuracy. This argument needs neither the approximation premise (4) nor any spectral assumption. Choose the first $k$ eigenvectors for each $D_i$. The other eigenvalues of $D_i/t_i$ are at most $1/k$. Their contribution is at least $(W-o(1))\log k$ after weighting, whereas the entire sum is at most $3n W\log L$ by rank. Now $W=O(1)$ by §3 and $\theta$ can increase to three. This proves (8).

One can even reveal the **total spatial momentum modulo $2\pi$** in physical units. Let $\Pi_q$ project onto a character of unit spatial translations, $q\in(2\pi/L)\mathbb Z^3\bmod 2\pi$, and put $D_{iq}=\Pi_qD_i\Pi_q$, $t_{iq}=\operatorname{Tr}D_{iq}$. Then
$$
 \sum_{i,q}\pi_i t_{iq}S(D_{iq}/t_{iq})
          \ \ge\ 3(n-1)W\log L-o(\log L).                         \tag{10}
$$
Indeed dephasing by these projections is averaging unitary conjugates, hence increases entropy weakly. The direct sum entropy separates into the displayed conditional term and a classical entropy at most $3\log L$ per unit mass. All states for each individual source lie in a finite spectral cut, also after dephasing. No distributional hypothesis on the incoming momenta is needed.

If an auxiliary system is tensored onto the transfer with additive energies and the measurement acts as the identity there, use the product energy basis. Then $C_y$ on the product is $C_y\otimes 1$. Each $D_{i,\alpha}$ is $D_i$ tensored with the pure spectator state $\alpha$. Both sides of (8), and the optimized singleton capture in (9), are unchanged because the spectator probabilities sum to one. This is exact even for a spectator with a very high density of states. The full destination count need not have this invariance.

## 6. The input can be forgotten

There is a stronger identity. Do **not** supply the incoming label to the output observer. Put
$$
 D=\sum_i\pi_i D_i,\qquad
 \sigma=D/W,\qquad p_i=\pi_i t_i/W .
$$
The choice of input law $p$ conditions on the measured weight. For $W=0$ take expressions multiplied by $W$ to be zero.

**Theorem 2.** The unconditional output and the classical input satisfy
$$
 \boxed{\quad W\big[S(\sigma)-H(p)\big]=3n W\log L+o(\log L).\quad} \tag{11}
$$
Here $H(p)$ denotes Shannon entropy. In particular for $W$ bounded below the conditional entropy of the classical input given the quantum output is $o(\log L)$ by (8). The individually large thermal entropies on the two sides cancel. Unlike subtracting two estimates with relative errors, this comparison controls the difference at the much smaller scale $\log L$.

Here is the stronger probability statement behind (11). Diagonalize $D$ with eigenvalues $d_j$ and eigenvectors $f_j$. Use the positive joint weights
$$
         m_{ij}=\pi_i\langle f_j,D_i f_j\rangle ,
         \qquad \sum_i m_{ij}=d_j .
$$
Their total mass is $W$. Ignore zero entries. For each fixed $\epsilon>0$ the mass outside
$$
          L^{-3n-\epsilon}<d_j/\pi_i<L^{-3n+\epsilon}                \tag{12}
$$
tends to zero. This holds for the lower bound from the number of placements and for the upper bound from the actual Wilson correlations.

For the lower bound fix $i$ and let $Q$ cut $D$ to $d_j\le\pi_i x$. Then $QD_iQ\le xQ$ because $D\ge\pi_iD_i$. The compression $QD_iQ$ has rank at most $L^{3n}$, so
$$
         \sum_{d_j/\pi_i\le x}m_{ij}\ \le\ xL^{3n},                 \tag{13}
$$
where here and below a condition on both indices in a sum runs over both. For the upper bound take the disjoint lists $2^{-h-1}<\pi_i\le2^{-h}$ for $h\ge0$. On list $h$ use the projection onto $d_j\ge 2^{-h-1}x$. Its total cost in (5) satisfies
$$
 \sum_{h\ge0}2^{-h}\#\{j:d_j\ge 2^{-h-1}x\}
                   \ \le\ 4W/x .
$$
This geometric summation counts *the same output observer* across the entire thermal range. For $x=L^{-3n+\epsilon}$ the cost is $o(L^{\gamma n})$ for some $\gamma<3$. Therefore (5)–(6) give vanishing captured mass for $U$ by arbitrary norm approximation, just as in (9). This proves (12). The upper-tail argument works for **any** positive reference operator of bounded trace in its own eigenbasis.

To pass to expectations, (13) makes the total excess of $\log(\pi_i/d_j)$ above $3n\log L$ at most one. In the other direction there is a uniform estimate
$$
 \sum_{ij}m_{ij}\frac{d_j}{\pi_i}
   = \mathbb E_{\mathbf y,\mathbf z}
       \|U_{\mathbf z}^*U_{\mathbf y}\|_\pi^2 \le C.                \tag{14}
$$
Expand $D$ in its two ways to see the equality, using the algebraic matrix adjoint on finite spectral inputs. Equivalently write the right side as the sum of squared scalar products of the two sets of outputs with just the first source weighted. All rearrangements of nonnegative sums are valid. The bound is (7) with $2n$ strict heights and Fourier integration. The reversed operators have reflected smooth compact profiles. No spatial separation is needed for this bound. Also $\sum_i\pi_i t_i^2\le C$ by Jensen and the same bound with identical placements. This proves integrability on the other tail and
$$
 \sum_{ij}m_{ij}\left|\log(\pi_i/d_j)-3n\log L\right|
                             =o(\log L)
$$
by (12), using the exponential tail bounds outside $[0,3n\log L]$. Finally $\sum_i\pi_i t_i|\log t_i|\le C'$ by the second moment. The individual sums with $|\log\pi_i|$ are finite at each regulator by Cauchy–Schwarz and finiteness of the shorter heat trace. Thus all entropies used in (11) are well defined, and
$$
 W[S(\sigma)-H(p)]
      =\sum_{ij}m_{ij}\log(\pi_i/d_j)+\sum_i\pi_i t_i\log t_i .
$$
This proves the claim. In particular neither a large number of thermally occupied phases nor an invisible factor of very high entropy can provide the additional $3n\log L$ in (11).

[Finite checks](checks/check_wilson_visible.py) verify the projection inequality for noncommuting cuts, Fourier selection for two successive jumps, spectator invariance, dyadic costs, the trace in (14) and the exact entropy subtraction.
