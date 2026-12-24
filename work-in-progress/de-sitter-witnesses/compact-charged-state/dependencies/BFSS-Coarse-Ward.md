# Coarse geometry of BFSS positions without a radius cutoff

The [curvature theorem](BFSS-Collective-Curvature.md) precludes treating a whole matrix as a tuple of commuting centers at its intrinsic scale. Here we change the resolution of the *measurement* and allow every color to escape to infinity. At coarse resolution the measured positions commute with even the fine position tests. The full spin resolvent has a scalar approximation in normalized trace norm and a useful squared-error estimate. Both are uniform over translations fixed before measurement. Certain consequences are uniform over translations **chosen after** measurement.

Use [OpenAI's supercharges (2.1), Proposition 2.1 and the undeformed form core](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), rank $n$, and $A_i=X_i/n^{1/3}$. Write $\tau$ for normalized trace on any indicated matrix space, $\|\cdot\|_2$ for its normalized Hilbert–Schmidt norm and $C_{ij}=[A_i,A_j]_{\rm mat}/i$. We use the joint configuration laws of physical unit vectors. No assumption on the moments of the matrices is made.

## 1. A bound on commutators tested by the state

### Lemma 1. A Ward estimate

Suppose $F$ is a bounded Hermitian matrix function of the tuple $A$ with pointwise $\|F\|_2\le b$ and Lipschitz constant at most $L$ in Hilbert–Schmidt metrics. For distinct $i,j$ and a physical unit input $g$,
$$
 \left|\mathbb E_g\,\tau(C_{ij} F)\right|
       \le C\left(b\sqrt{\mathfrak q_n[g]/n^{7/3}}+L\right).        \tag{1}
$$
It suffices that the expression under expectation be bounded or defined by compact form approximation. One may sum a fixed number of tests, requiring boundedness only of the sum. Complex matrix tests follow by real and imaginary parts.

**Proof.** On the compact core test the supercharge $Q_v$ by Clifford multiplication $\theta(-\gamma^{ij}v)\cdot F$ in the sign convention of OpenAI (2.1) for $i<j$, projecting onto traceless color. Average the anticommutator over the sixteen orthonormal labels. The multiplier part is $\langle [X_i,X_j]_{\rm mat}/i,F\rangle=n^{5/3}\tau(C_{ij}F)$ by orthogonality of the skew gamma products. The first-order derivative on the input cancels by $\operatorname{tr}(\gamma^k\gamma^{ij})=0$. A derivative on $F$ contributes, for each spatial index and label, a Clifford bilinear with coefficient matrix of operator norm at most $n^{-1/3}L$. By singular value decomposition and the unit Clifford norm $1/\sqrt 2$, its norm costs at most $n^{5/3}L/2$. Finally the testing multiplier has norm at most $\sqrt{n/2}\,b$ by the CAR, so Cauchy–Schwarz on the original pairing proves (1). Use weak derivatives or smoothing, and pass by core approximation for bounded tested sums. $\square$

In a tensor product of two physical systems the same estimate applies to each block using its own derivative and energy. For example, for $C_{ij}\otimes I$ paired with a joint matrix test, first take the normalized partial trace over the second block and any finite spin indices. This contracts normalized Hilbert–Schmidt norm, including on tests of variations. On the transposed second block use the analogous trace followed by transposition. The proof also applies to a joint input without independence, by using the test on one factor at a time. No differentiation in the other factor enters.

## 2. Centrality at large resolution length

For a real center $a$, length $s>0$ and Hermitian $A$ let $U_s(A-a)=1-2i((A-a)/s+i)^{-1}$. For distinct indices, lengths $s,t\ge1$ and any centers,
$$
 \mathbb E_g\|[U_s(A_i-a),U_t(A_j-b)]\|_2^2
 \le \frac C{st}\left(\sqrt{\mathfrak q_n[g]/n^{7/3}}+1/s+1/t\right).      \tag{2}
$$
Indeed put $G=((A_i-a)/s+i)^{-1}$, $H=((A_j-b)/t+i)^{-1}$. Use
$$
              [G,H]=GH\,\frac{i C_{ij}}{st}\,HG .
$$
Pair with the adjoint of the left side, then cycle onto the commutator. The remaining test is a product of bounded contractions and a commutator, with Lipschitz cost $C(1/s+1/t)$. Apply (1). In particular the commutator bound still tends to zero when only one resolution length increases.

## 3. Resolvent comparison for the full spin matrix

We use two kinds of tuples $V$ with $1\le d\le9$ components.

* Take any sublist of the $A_i$ with arbitrary scalar shifts.
* Take the corresponding differences $A_i\otimes I-I\otimes B_i^t$ with arbitrary scalar shifts. Here $B_i=Y_i/m^{1/3}$ in the second system of size $m$. One may first rotate the second tuple by a fixed orthogonal matrix and multiply by a bounded real constant. In particular for comparable ranks both blocks can use the common denominator $n^{1/3}$.

Put $v_i=V_i/t$ with $t\ge1$, and
$$
 D=\sum_i\gamma^i\otimes v_i,\qquad
 P=(1+\sum_i v_i^2)^{-1},\qquad Q=(1+D^2)^{-1}.
$$
Tensor $P$ with spin identity when necessary. In the two cases let $e$ be the energy expectation divided by $n^{7/3}$ or the sum of the two energies divided by their respective rank powers. Spin traces as well as color traces are normalized.

### Theorem 2. Full spin resolvent at any position

One has the pointwise equality and expectation bound
$$
 \begin{split}
   \|(1+D^2)^{1/2}(Q-P)\|_2^2
       &= \tau(Q-P)\ge0,\\
   \mathbb E_g\,\tau(Q-P)&\le C t^{-2}\left(\sqrt e+1/t\right).
 \end{split}                                                       \tag{3}
$$
In particular, with $D_0=t D$,
$$
 \begin{split}
 \mathbb E_g\|(D+i)^{-1}-(D-i)P\|_2^2
          &\le C t^{-2}(\sqrt e+1/t),\\
 \mathbb E_g\sum_i\|[V_i,P]\|_2^2 &\le C(\sqrt e+1/t).
 \end{split}                                                       \tag{4}
$$
The constants are independent of the centers and ranks. They may depend on the upper bound on the relative scale factor.

**Proof.** Write $D^2=\sum_i v_i^2+\mathcal C$. Spin orthogonality gives $\tau(P\mathcal C P)=0$. Expanding the square gives $\tau(Q-2P+P(1+D^2)P)=\tau(Q-P)$. The resolvent identity gives $Q-P=-P\mathcal C Q$. In this trace each curvature term is a commutator in one of the blocks times $t^{-2}$ and a bounded spin coefficient. Its test $QP$ costs $C/t$ in Lipschitz norm. In fact $Q$ is a linear combination of the two resolvents of $D$ at $\pm i$, and $dP=-\sum_i P(v_i\,dv_i+dv_i\,v_i)P$ with $\|v_iP^{1/2}\|\le1$. For a rotated tuple expand into the fixed list of commutators. This proves (3) by (1), including unbounded configurations since the tested sum is bounded. For (4) use $(D+i)^{-1}=(D-i)Q$ and $\|[D,P]\|_2\le2\|D(Q-P)\|_2$, then spin orthogonality. $\square$

At zero energy the commutator on the second line of (4) tends to zero even in **unscaled** units of $V$. For a general bounded band we use the extra $t^{-2}$ in the commutator with $v$.

## 4. From integrals to estimates at measured configurations

We record the uniformity needed for escaping sequences. A physical unit input in this section belongs to the band $[0,\Lambda n^{7/3}]$ or the corresponding tensor product of two bands of comparable ranks. For two bands we may enlarge to a spectral band of the **sum** Hamiltonian with an adjusted constant. All constants below may depend on these bounds. The spatial variables use the same normalizations as above.

### Proposition 3. High probability estimates on dyadic scales

For all dyadic $t\ge1$ the following bounds hold simultaneously outside an event of probability at most $e^{-c n^2}$, at large enough $n$.
$$
 \begin{array}{ll}
 \displaystyle \|Q-P\|_2+\sum_i\|[V_i/t,P]\|_2\le C t^{-1/2}
   &\text{for any one prescribed tuple of differences or single block},\\[2mm]
 \displaystyle \sum_i\|[V_i/t,P]\|_2\le C t^{-1/2}
   &\text{for every shift of each single-block sublist}.
 \end{array}                                                       \tag{5}
$$
The first bound also allows a polynomial number of prescribed placements. For any **fixed** dyadic $t$ one also has, outside probability $e^{-c_t n^2}$,
$$
 \sup_{a,b\in\mathbb R}
        \|[U_1(A_i-a),U_t(A_j-b)]\|_2\le C t^{-1/4}                \tag{6}
$$
for every pair of indices. The constant on the right is independent of $t$.

**Proof.** Here are details of the amplification. If a nonnegative gauge-invariant observable $F$ has $\mathbb E_g F^2\le b^2$ for all unit inputs of energy at most $B n^{7/3}$, then any unit input supported in $F>2b$ costs at least that energy. Choose $B$ larger than four times the upper band coefficient. If $F$ has Lipschitz constant $L n^{-5/6}$ in physical coordinates, crossing from $2b$ to $3b$ in increments $K L/n^2$ gives a cardinality of order $b n^2/L$ steps. At each step the norm squared of restriction on the band drops by a factor at most $(\Lambda'+C/K^2)/B<1$ by [spectral localization](BFSS-Large-Rank-Exclusion.md#theorem-1-exponential-exclusion-at-large-rank). Here $\Lambda'$ is the adjusted band coefficient, and $K$ is sufficiently large. This works also on the product since the scalar cutoff form error is half the squared full gradient.

For a **countable** collection with the same constants and with at most $M$ of the events $F>2b$ covering any given point, apply the same estimate to the sum of the restricted squared norms on a single input and then take the supremum. In the energy pairing use Cauchy–Schwarz in the collection index and the fact that the Hamiltonian preserves the band. The initial squared sum costs at most $M$. Finite subcollections suffice and one passes by monotone limits. The union probability at $3b$ is thus bounded by $C M\exp(-c b n^2/L)$ when the step count is large.

For (5) take $b=C_B t^{-1/2}$ by (3)–(4), and $L=C/t$. The Lipschitz assertion for the normalized commutator follows because $v_iP$ and $Pv_i$ have bounded derivatives as functions of $v$: use the formula for $dP$ and the bounds on $v_iP^{1/2}$ and $P^{1/2}v_j$. For the second bound alone, a center grid of spacing a small constant times $\sqrt t$ suffices, absorbing the interpolation error in the final constant. The multiplicity is polynomial in $n,t$. Indeed $\|[v_i,P]\|_2\le2\|P^{1/2}\|_2$, so if the bound fails at $2b$ then each shift is within $C t/b$ of the spectrum of its corresponding $A_i$, by $P\le(1+v_i^2)^{-1}$. This gives the polynomial count even for unbounded positions. Summing $\operatorname{poly}(n,t)\exp(-c n^2\sqrt t)$ over dyadic $t$ proves (5).

For (6) apply (2) with $b$ in the amplification argument equal to $C_B t^{-1/4}$ and $L=C$. At fixed $t$ a grid of sufficiently small fixed mesh suffices. A large commutator requires both resolvents to have operator norm bounded below, so the two shifts must again be near their respective spectra. This proves (6). $\square$

[Checks](checks/check_bfss_coarse_ward.py) verify the noncommuting resolvent identities and the dyadic estimates used in [the argument at infinity](BFSS-Escaping-Geometry.md).
