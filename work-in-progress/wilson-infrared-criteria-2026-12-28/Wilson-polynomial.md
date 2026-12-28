# A polynomial test on thermal destination counts

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the derivation and proof review. Use the actual homogeneous funded Wilson regulators with the hypotheses of [Wilson capacity](Wilson-capacity.md#1-a-quantitative-bound-in-the-original-thermal-law), the [all-period bounds][bounds] and [fixed-period mesh convergence](Wilson-stress.md#51-actual-cutoff-values-including-spatial-ties). Keep the original periods and couplings. Limits take the mesh first, then the chosen volume sequence. Write $m_\xi$ for the bottom of positive spectrum in character $\xi$, with value $+\infty$ for empty positive spectrum, and $\nu$ for the full-support character law.

## 1. Any polynomial on a positive thermal fraction

For $0<u<v$ use the simultaneous transfer and translation eigenbasis of [Wilson matching §1](Wilson-matching.md#1-the-observable-and-the-conclusion), with $\pi_i=\lambda_i^M/Z$, $\lambda_i=e^{-aE_i}$ and $L=Ma$. Count destinations with multiplicity,
$$
 d_i=\#\{j:u\le E_j-E_i\le v\}.
$$
There is no subtraction of the source entropy, no energy cutoff on the sources and no condition on the Perron probability.

**Theorem 1.** For every fixed integer $n\ge 1$ and $D_L=o(L^{3n/2})$,
$$
  \liminf \sum_{d_i>D_L}\pi_i \ \ge\ \nu\{m_\xi<v/n\}.             \tag{1}
$$
Thus a bound by **any polynomial in physical side length** on a fraction $\delta>0$ of thermal rows forces at least that fraction of characters to have a positive gap. Choose $n$ with $3n/2$ strictly larger than the polynomial degree. A bounded polynomial moment $\sum_i\pi_i d_i^\alpha=O(L^s)$ for any $\alpha>0$ gives a gap at least $v/n$ on the entire support for $3n\alpha/2>s$. Use Markov's inequality with an intermediate exponent, then continuity of positive-window forms and full support. In particular if every phase is gapless, the count exceeds every fixed polynomial in thermal probability.

The same proof tests a *region* of momentum after folding by integer physical translations. Write $\bar p_i=p_i\bmod 2\pi\mathbb Z^3$. For an open set $Q$ of this three-torus restrict $d_i$ to $\bar p_j-\bar p_i\in Q$. For every $q_0\in\mathbb R^3$ with $\bar q_0\in Q$ and $u<|q_0|<v$ the right side of (1) may then be replaced by
$$
             \nu\{m_\xi<\sqrt{v^2-|q_0|^2}/n\}.                   \tag{2}
$$
This counts all aliases. The proof of (1) uses no momentum restriction.

**Weighted bins.** For the [Wilson count](Wilson-count.md#1-count-the-destination-states-once-per-source-bin) $R$ use bins with $h_B$ retained source rows apiece. The same bound $\nu\{m_\xi\ge v/n\}$ on the upper limiting retained thermal probability holds if
$$
             \sum_B h_B d(B+[u,v])=o(L^{3n}).
$$
If $H_L=\sum_B h_B<\infty$, it suffices that
$$
                   H_L(\max_B h_B)R=o(L^{3n}).
$$
Indeed discard rows of probability less than $\epsilon/H_L$, losing at most $\epsilon$. A bin still in use has $e^{-Lb_B}/Z\ge\epsilon/H_L$. Hence the first sum with the trimmed multiplicities costs at most $H_L(\max_B h_B)R/\epsilon$. Apply the direct Gram estimate in §2 and the row argument in §5, then let $\epsilon$ decrease to zero.

Thus a polynomial binned count with polynomial effective source support gives a positive gap for the retained fraction. In particular under gaplessness almost everywhere, a polynomial binned count can retain a positive probability only by using more than polynomially many rows. The [finite example in §6](#6-the-source-multiplicity-in-the-binned-count) explains why this qualification matters.

These are implications for the running family. A polynomial upper bound on a positive fraction has not been proved. In particular (1) does not give a deficit by itself.

## 2. The two estimates for sparse rows

For a preparation with insertion matrix $A$ of width $s$ steps and fixed positive buffers write
$$
                 X_{ij}=Z^{-1/2}\lambda_i^{(M-2s)/2}A_{ij}.
$$
Take a family of $K\asymp L^{3n}$ preparations, written $A_y$, of common fixed physical width. A fixed finite sum of such families is allowed. For each family we shall have

* the Gram matrix of $(X_y)_y$ as Hilbert–Schmidt vectors has operator norm at most $C$,
* the balanced fourth moment $Z^{-1}\|T^{(M-4s)/4} A_y\|_4^4$ is at most $C$.

Fix a closed subinterval of $(u,v)$ and, for the folded result, a compact subset of $Q$. Call edges meeting these stricter requirements inner edges. Denote $S=\{i:d_i\le D_L\}$. Then
$$
  \frac1K\sum_y\sum_{i\in S,\ i\to j\ {\rm inner}} |X_{y,ij}|^2=o(1).      \tag{3}
$$

**Frequent sources.** There are at most $H= L^{3n/2}$ sources of probability $\ge 1/H$. The coordinate space of the indicated edges from such sources has dimension at most $HD_L$. The Gram bound gives at most $CHD_L/K$ in (3) by summing the Bessel inequality over these coordinates. More generally any row set with $o(L^{3n})$ inner edges costs $o(1)$ by this argument alone.

**Rare sources.** The remaining source energies satisfy $E_i\ge b=\max(0,L^{-1}\log(H/Z))$, so $e^{-Lb}/Z\le 1/H$. Divide $[b,\infty)$ into intervals of a fixed width $w>0$ smaller than the energy margins of the inner edges. For the folded result partition the folded source momenta into a fixed finite number of sets of diameter smaller than the momentum margin. In each occupied cell choose one rare source in $S$. All inner destinations from the cell are among that source's $d_i$ destinations, hence number at most $D_L$. Therefore the weight of any disjoint matching of such edges is at most
$$
                 C_Q D_L\sum_{k\ge0}e^{-L(b+kw)}/Z
                 \le \frac{C_QD_L}{H(1-e^{-Lw})}.
$$
Here $C_Q=1$ without the momentum restriction. Apply [Wilson capacity (4)](Wilson-capacity.md#2-an-assignment-inequality-without-a-factor-of-two) with one preparation, no Fourier factor and just this edge set. Its projection proof works for arbitrary matrices and subgraphs. The second hypothesis bounds the remaining cost in (3) by $O(\sqrt{D_L/H})$. More quantitatively, using $H=(K^2/D_L)^{1/3}$ instead for $D_L\ge1$ bounds (3) by $O((D_L^2/K)^{1/3})$.

This argument is why multiplicity of the *source* list does not have to be controlled separately. Counting pairs alone would pay for every low-probability source.

## 3. Preparations and a dyadic subdivision at the original period

Fix $N\ge n$. Choose $N$ small disjoint cubes inside $[L/8,L/4]^3$ in strictly increasing order in **each** coordinate. Their side and all coordinate gaps are fixed positive fractions of $L$ depending on $N$. Use integer physical positions in these cubes. Average over ordered choices of $n$ distinct cubes and a position in each. For each chosen cube take a translate of one of a fixed list of compact buffered point-word sums with spatial differences
$$
       \mathcal D=\prod_{\alpha=1}^3(\tau_{e_\alpha}-1)^d,\qquad d>3n.
$$
Multiply the $n$ translates in the same time slab. Every factor has its own difference. For fixed cubes and labels this is a family of $K\asymp_N L^{3n}$ preparations. Averaging over the cube choices and summing over finitely many label choices preserves (3).

The balanced fourth moments are bounded by [the separated all-period bounds][bounds], since the four time slots are buffered and distinct centers in one slot are macroscopically separated. The ordinary Gram entry for two tuples $y,z$ in the same cube choices is at most
$$
                  C_N(1+\max_{j,\alpha}|y_{j,\alpha}-z_{j,\alpha}|)^{-d}.   \tag{4}
$$
Hence row sums are bounded by $d>3n$. Here is the proof for calibrated insertions, including interior centers.

**Fractional cuts.** In any transfer direction split the circle into a fixed dyadic number $p\ge2$ of length-$M/p$ cells, in lattice units, with cuts a fixed positive physical distance from all insertions. The cuts can be fractional. For a cell operator $C=T^r B T^s$ with exterior free powers $r,s$ and integer-width core $B$ consisting of separated insertions,
$$
                             \|C\|_p^p\le C_p Z.                     \tag{5}
$$
Use the normalization and $Z$ in this direction. For $p=2$ the central and exterior gaps have sum an integer, since $2(r+s)$ is integral. By three-lines the norm is log-convex when varying $s$ and varying $r$ oppositely. Thus one can replace $2s$ by either its floor or ceiling at an upper bound given by the larger endpoint. Both gaps are now integers. Glue the two copies and use [the same bounds][bounds]. For $p>2$ make the same rounding of $2s$ and write
$$
     \|C\|_p^p=\|T^r (B T^{2s}B^*) T^r\|_{p/2}^{p/2}.
$$
The enlarged core has integer width and twice the cell length is assigned to it including padding. Continue to $p=2$. The number of rounding steps is fixed. All copies stay separated because the original cuts have fixed physical margins, and the total period is exactly $M$. Empty cells give $Z$ directly. Imaginary powers on strip boundaries in the log-convexity argument are contractions by positive spectral calculus.

**Interior differences.** For large maximum displacement $D$ in (4), take one maximizing axis and the lesser of the two corresponding centers. Its gap on the right is at least $D$ before bounded support offsets. On the left it has free distance at least $c_N L$. Choose the dyadic $p$ above with $L/p<c_N L/4$. As in [Wilson capacity §3.1](Wilson-capacity.md#31-four-independent-positions-on-the-full-circle-in-each-axis), move this one undifferenced center by a complex physical displacement with real part bounded by a small fixed multiple of $\min(D,L/p)$, rounded down to whole steps. At either real endpoint place the right cut of its cell between one quarter and one half of $\min(D,L/p)$ to the right of the original center. Vary within this range to keep all cuts clear of the finitely many insertions. This is possible for sufficiently large $D$. The left cut is in the long free gap. Imaginary powers in the two gaps can be placed on the adjacent cuts as contractions. By (5) and Schatten Hölder the normalized trace is bounded on both boundary lines. Positive spare powers give bounded holomorphy on the strip at fixed cutoff. Three-lines and Cauchy's derivative bound, integrated over the $d$ retained unit steps, yield (4) since $\min(D,L/p)\gg_N D$. Expand all other differences in this argument. Bounded $D$ uses the separated bounds directly. This proves both hypotheses of §2 without divisibility by $p$.

## 4. Which phases can occupy distant cubes?

For each of the $N$ cubes choose independently one uniform center. Consider the averaged expectation of one arbitrary compact separated array $B_j$ at each such center. Finite linear combinations, complex coefficients and empty arrays are allowed. Their times and internal displacements are fixed. Let $b_j(\xi)$ be the expectation of this array in the component. After passing to a common subnet, there is a probability $\Gamma_N$ on the $N$-fold product of the character space, each marginal $\nu$, for which the limit is
$$
                    \int \prod_{j=1}^N b_j(\xi_j)\,d\Gamma_N.        \tag{6}
$$
Only the marginals are specified. The proof does not require the phases in different cubes to agree or to be independent.

**Replacing one array.** Joint cluster points exist by [the fixed-arity bounds][bounds] and product compactness, taking the two limits in order. For one specified center $j$,
$$
    |\lim \mathbb E\prod_k B_k|\ \le\ C_{(B_k:k\ne j)}\|b_j\|_{L^4(\nu)}.        \tag{7}
$$
For this estimate use reflection Cauchy–Schwarz first in coordinate one, with a cut just beyond $j$ to its right, at a fixed large physical distance $S$, and the opposite cut. The half containing $j$ contains precisely the earlier centers too. The square of the other half is bounded independently of $B_j,S$ by separation. In the retained square the center and its mirror, carrying $B_j$ and its reflected adjoint, now have **largest second coordinate**. All earlier centers and mirrors have smaller second coordinates by macroscopic margins. Cauchy–Schwarz in coordinate two isolates this pair alone in one half, with the nearer cut a fixed large distance $R$ beyond the pair toward the earlier centers. The complementary square again costs a constant independent of $B_j,S,R$. The chosen cubes lie in a short arc in both coordinates, so the opposite cuts are free. Take each cut at an integer site plane or halfway between site planes, with its opposite at distance $M/2$ steps. Both doubled gaps in each reflected trace are then integral. Positivity of the transfer allows either parity. Rounded cuts and bounded internal displacements do not affect the argument.

The final square is a compact four-copy array after a common translation. Take the prescribed limits, then $R\to\infty$. Vacuum projection in coordinate two gives the integral of the squared modulus of the single-pair component expectation. As $S\to\infty$ this expectation tends to $|b_j|^2$ in each character by vacuum projection in coordinate one. Fixed reflected norms and heat contraction bound it uniformly in the character and in large $S$. This proves (7) after the two square roots. Empty complementary halves cost one. The same argument works for an averaged cluster point since the final array, up to translation and rounded placements, is independent of the centers.

**Positivity.** Thus a joint cluster point is multilinear in the component functions on the real span of real expectation functions. Real and imaginary parts can be taken using reflected adjoints. If every such function is nonnegative the value is nonnegative. Indeed approximate each function in $L^4(\nu)$ by component expectations of time-reflected squares of preparations. To see this, approximate its continuous square root uniformly by polynomials in whole-word expectations and their conjugates, using [the ground-algebra argument of Wilson capacity §4](Wilson-capacity.md#4-counting-the-dimension-in-each-component). For each monomial stack whole words in positive time, with the initial gap and all intervening gaps tending to infinity. Vacuum projection gives that monomial times the vacuum vector in every component. Taking a finite sum and its reflected square yields the required approximation. Fixed slab bounds and heat contraction as in the cited proof justify dominated convergence for each polynomial. Make replacements one at a time using (7), choosing each error after the preceding replacements are fixed. The final product of squares, with a common time plane, has nonnegative expectation by reflection positivity on the actual tori.

The resulting positive multilinear form has norm one on real functions in the supremum norm, by comparison with constants in each slot (split a bounded real function using $(1\pm b)/2$ after normalization). The span is uniformly dense in continuous real functions. To see why increasingly separated stacks approximate products of expectations uniformly, note that for a fixed vector the squared norm of the heat-contracted part orthogonal to the vacuum is continuous in $\xi$ and decreases to zero on the compact character space, hence converges uniformly by Dini's theorem. Iterate using fixed slab bounds. Apply Stone–Weierstrass as above. Extend by continuity. To obtain (6) choose finite partitions of unity of shrinking mesh on the character space, weight tuples of representative points by the form on the corresponding partition functions and take a weak limit. The weights are nonnegative and sum to one. The marginals follow from one compact array and translation invariance. Complex arrays follow by linearity.

## 5. A row estimate without a phase concentration hypothesis

Take a finite list $F_l$ as in §3 in a common time slab. For each ordered choice of $n$ distinct cubes and their positions $y$, sum over all $n$ label choices $\ell=(l_1,\ldots,l_n)$. Write $A_{y,\ell}$ for the product insertion matrix. Define
$$
 B=\mathbb E_y\sum_\ell A_{y,\ell}A_{y,\ell}^*,\qquad
 w_i=\lambda_i^{-2s}B_{ii},\qquad
 b(\xi)=\sum_l\|F_l\|_\xi^2 .
$$
Here $\mathbb E_y$ includes the uniform choice of distinct cubes. The row sum $\sum_i\pi_i w_i$ is the total averaged mass of the matrices $X$ in §2. Write $\rho_\xi$ for the sum of the component joint energy and folded-momentum measures of the $F_l$, of mass $b(\xi)$. Momentum can be omitted throughout for (1).

To describe the limiting averaged thermal transition measure, in the heat variable $e^{-(E_j-E_i)}$ and folded momentum, sample the characters according to $\Gamma_N$, choose $n$ distinct indices uniformly in order, convolve their $\rho_{\xi_j}$ by adding energies and momenta, and average. Indeed for each nonnegative integer heat power and each integer spatial shift, the trace is the expectation of the product of $n$ compact two-word arrays with just that common relative displacement and heat gap. Apply (6) and the component spectral theorem. As in [Wilson matching §4](Wilson-matching.md#4-local-convergence-on-the-momentum-grid), one higher moment controls tails for each fixed power. Limiting moments are bounded by $(\sup b)^n$, and the limit is determined on $[0,1]$ times the momentum torus. This proves weak convergence and bounds the upper limiting mass outside the inner window by the limiting integral of one minus any continuous test between zero and one supported in that window.

**Even powers of the row error.** For any fixed even integer $P\ge 2$, put $C=B-T^{2s}$. At every sufficiently large regulator,
$$
 \sum_i\pi_i |1-w_i|^P
 \le Z^{-1}\operatorname{Tr}(T^{M-2sP} C^P).                         \tag{8}
$$
Indeed $C$ is self-adjoint, so $|C_{ii}|^P\le(C^P)_{ii}$ by scalar Jensen in its spectral measure. The power of $T$ outside is exactly the one needed in the row weights. All slots on the right are adjacent, with positive internal buffers. The positions of empty slots in the expansion may affect the finite traces. Each occupied cube used just once still contributes its translation-invariant expectation in (6), independently of these time offsets. This use of consecutive slots avoids changing the period or assuming analyticity of the vacuum pressure.

Expanding (8), the term with $j$ occupied pairs samples $j$ independent ordered $n$-tuples of distinct cubes. Repeated cubes among the $nj$ indices cost $O_{P,n,F}(1/N)$ in total because their probability is $O_{P,n}(1/N)$, and all arrays are uniformly bounded by [the separated bounds][bounds]. Within a slot cubes are distinct, and between slots the time buffers separate all points. For distinct indices (6) gives exactly the joint moment of the corresponding $nj$ functions $b$. Sampling independently *with* replacement from the $N$ indices in that expression also costs $O_{P,n,F}(1/N)$. Hence with $x=N^{-1}\sum_j b(\xi_j)$,
$$
 \limsup\sum_i\pi_i|1-w_i|^P
       \le \int (1-x^n)^P\,d\Gamma_N+O_{P,n,F}(1/N).                \tag{9}
$$
All statements involving a cluster point refer to limits along that subnet. The error is independent of the chosen cluster point.

**Choice of labels.** Given any $\theta$ strictly below the right side of (1) or (2), choose compact inner windows of energy and, when used, folded momentum so there are finitely many detectors whose *ideal* component measures are supported in a common compact set $U$ with $nU$ strictly in that inner window. Their summed squared norms $b_*(\xi)$ can be chosen to satisfy
$$
                  0\le b_*\le1,\qquad \int b_*\,d\nu>\theta.         \tag{10}
$$
Here are details. In (1) use the one-factor energy interval $(u/n,v/n)$. For (2) also restrict to a small neighborhood of $\bar q_0/n$ (meaning the class of $q_0/n$) whose $n$-fold sum stays inside $Q$. The boost orbit of any positive-energy point below the respective threshold meets the open window, in (2) by taking spatial momentum $q_0/n$. Spatial differences preserve detection in the open set by [the no-plane argument](Wilson-momentum.md#3-a-uniform-four-word-bound). Totality, continuity of compactly filtered forms and compact exhaustion give finitely many point-word sums with continuous joint filters of compact support in this open set, jointly detecting a set of measure greater than $\theta$. A common compact support $U$ works with strict margins for its sum. If the total squared norm is $a(\xi)$, multiply every vector by $(\delta+a(\xi))^{-1/2}$ for sufficiently small fixed $\delta>0$. This proves (10).

Approximate these vectors by actual fixed point-word sums with the common differences to arbitrary accuracy in component norm uniformly in $\xi$. Use heat polynomials and integer spatial shifts for continuous filters on the heat interval times the momentum torus. Use the uniformly convergent stacks in §4 for the continuous coefficient, adjoining whole words beyond the filtered preparation before the common outer spatial difference. The last operation is bounded and acts on the surviving preparation since the vacuum coefficients are translation invariant. Padded empty time at the far end preserves the prepared vectors. These approximations imply uniform convergence of total masses and of expectations against every bounded spectral test of norm at most one by Cauchy–Schwarz. Hence for an inner window test equal to one on $nU$, the total leakage of the averaged limiting transition measure can be made arbitrarily small uniformly in $N,\Gamma_N$. Also $b$ can replace $b_*$ or conversely in (9) at arbitrarily small cost for fixed $P$.

**Conclusion.** On $S$ the inner contribution vanishes by (3). Thus $\limsup \sum_{i\in S}\pi_i w_i$ is bounded by the leakage. Since $(1-w)^P\ge1-Pw$ for $w\ge0$, (9) bounds the upper limiting mass of $S$ by
$$
        1-\theta + \sup_{0\le t\le1}\big[(1-t^n)^P+t-1\big]
           +O_{P,n,F}(1/N)+\text{approximation errors}.
$$
Indeed use $b_*$ in (9) and the marginal identity in (10). The supremum tends to zero since on $[0,\epsilon]$ it is at most $\epsilon$, and on $[\epsilon,1]$ at most $(1-\epsilon^n)^P$. Choose $P$ large first, then fix the approximations including the leakage multiplied by $P$, then take $N$ large. All these choices precede the physical limits and the bound holds for every cluster point. Finally increase $\theta$ to the claimed value. This proves (1) and (2).

The same last argument applies to any retained row set on which (3) is obtained directly from its edge count. This gives the binned assertion in §1. The estimate separates physical volume growth from cutoff growth. An upper bound polynomial in $M$ instead of $L$ does not suffice.

## 6. The source multiplicity in the binned count

The two hypotheses of §2 alone allow the $L^{3n/2}$ scale. Here is finite linear algebra illustrating the issue. Use $H$ source levels in $[0,L^{-2}]$, a single one at zero, and $H$ destinations at one fixed energy strictly inside $(u,v)$. Give them the weights of §1. For $K=H^2$ take
$$
       A_{p,q}=T^s U_{p,q},\qquad U_{p,q} e_j
       = e^{2\pi i p j/H}e_{j+q},
       \quad 0\le p,q<H ,
$$
where each $U$ maps the destination basis to the source basis with indices modulo $H$ and vanishes on sources. Then $Z\sim H$. The vectors $X_{p,q}=Z^{-1/2}T^{M/2}U_{p,q}$ have bounded Gram norm since the $H^{-1/2}U_{p,q}$ are orthonormal and $H/Z$ is bounded. Their balanced fourth moments are at most one by $U_{p,q}U_{p,q}^*=P_{\rm source}$. Every source has relative squared row weight one and exactly $H$ destinations. A single source bin costs $H/Z=O(1)$ and the destination bin adds nothing. This example concerns only the two matrix estimates. In the Wilson problem, improvement beyond them must use more information about the preparations or about the low-energy states.

[Checks](checks/check_wilson_polynomial.py) cover the sparse-row inequalities, the Weyl example, the rounding of fractional cuts and the scalar optimization in §5.

[bounds]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L46-L52
