# A bound of five on the spectator degree

In the [Fourier prescription](BFSS-Production-Kernel.md#2-the-internal-and-state-terms) the direct internal terms can have large apparent powers of the spectator momenta. There are two cancellations. The scalar second-order part of the physical square lowers the order of the incident wave. Moving a charge in the **sum** of the internal terms then lowers the order of the amplitude. The second cancellation requires control of the flux of an internal cutoff.

### Theorem 1. Spectator degree at fixed transfer

Use the formula **before** the incident harmonic projection and finite recovery. Take one pair frame, with incoming momentum $n$, outgoing momenta $(p,r)$ and direct transfer $q=p-n$. Undo the unit scale by using homogeneous plane-wave symbols. Work on
$$
               2q\cdot n+q^2+r^2=0 . \tag{1}
$$
Combine the direct terms of the second integral in [formula (4)](BFSS-Full-Production.md#1-formula), the direct correction and the direct state term. At fixed $q\ne0$ their sum, with $p=n+q$, has a representative of polynomial degree at most **five** in $n$ on (1). The degree counts the outside charges. The coefficients in $r$ are polynomials with the allowed additional factor $M(r)^*$ of [the outgoing solution](BFSS-Collinear-Production.md#1-the-internal-flux). The statement holds over the transfer coefficient ring of the original Fourier prescription, including after separating the rational, square-root and logarithmic coefficients. It does not concern the independent-axis product or the crossed transfer.

Here the degree can be taken in the eight free affine coordinates of $n$ on (1). In the proof below all reductions can also be made using $n\cdot q=-(q^2+r^2)/2$, with **no division by $q^2$**. This distinction matters for polar coefficients at complex null transfer.

## 1. A stronger order bound for the incident lift

Write $B=L^0$ for the outer vacuum at zero internal ratio, $d$ for the free spectator charge, $Q$ for one unit physical charge, $Q_y$ for its internal part including the spectator grading, $h=d^2$ and $H=Q^2$. We use [OpenAI, Proposition 2.1 and Theorem 1.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). Expand the moving factors of the [ninth lift](BFSS-Ninth-Lift.md#theorem-2-simultaneous-cancellation-below-ten) in weights at fixed internal variables and write
$$
 T_j=B u_j+w_j,\qquad B^*w_j=0,\qquad T_0=B\Phi .
$$
The order counts right spectator derivatives. We claim
$$
     \operatorname{ord} T_j < j/2\quad(0<j\le9),\qquad
     \operatorname{ord} w_j < j/2\quad(9<j\le10).
 \tag{2}
$$
Half steps are included. The slow coefficients at half-odd weights vanish by reflection. The estimates below take place in the formal expansion with the internal shell bounds of the ninth lift.

The [charge expansion](BFSS-Three-Color-Lift.md#3-the-moving-section-and-coefficient-bounds) gives
$$
 H_{-1}=\mathcal N,\quad H_{-1/2}=0,\quad B^*H_0B=Q_y^2 .
$$
Indeed the leading fast charge anticommutes with $Q_y$, and the anticommutator involving that leading charge compresses to zero. Besides $h$ the first single spectator derivative in $H$ costs weight at least two and a double derivative at least five by [the center metric calculation](BFSS-Three-Color-Lift.md#5-removing-the-slow-charge-defects-and-the-third-derivative). Commuting $h$ through a coefficient adds at most one derivative at weight two. On $T_0$ the projected single derivative at this weight vanishes, giving
$$
                B^*(H_2 B\Phi-B\Phi h)
                    \quad\text{has order zero}.                 \tag{3}
$$
For this, the coefficient $Q_1$ has $B^*Q_1B=d$. This is the weight-one compression in the charge expansion, also for the fixed section. Indeed the weight-one section correction has zero overlap with $B$ by the parallel phase at zero and $Q_y$ preserves the fixed splitting. The half-odd fast powers do not contribute to this compression. The off-diagonal blocks of $Q_1$ have no spectator derivative, since its principal coefficient preserves $B$. Consequently $B^*Q_1^2 B-h$ has order zero. The only other possible spectator derivative in $H_2$ comes from $Q_{5/2}$ paired with the leading fast charge, zero in compression. This proves (3).

Here are details of the induction, including the scalar state component which the internal equation alone would leave undetermined. At the step of eliminating the effective charge $a_l$, $3\le l\le9$, suppose lower effective corrections already removed. Use the lift with those earlier center changes only, so the raw new slow solves still have zero state pairing before right composition. For
$$
                Z=QT-Td
$$
one has $Z_j=0$ below $l$, $Z_l=B\Phi a_l$ and $Z_{l+1/2}=0$. These follow from the moving recursion through the next half step and $T_{1/2}=0$. Thus
$$
 H T-T h=QZ+Zd
$$
vanishes through $l$, using $Q_y\Phi=0$. At $l+1$ its $B\Phi$ compression is $\{d,a_l\}$. The leading fast charge dies in compression, and transferring $Q_y$ onto the state at this step is justified by the [cutoff estimate at ten](BFSS-Ninth-Lift.md#theorem-2-simultaneous-cancellation-below-ten). One can retain the full raw slow coefficient through $l+1$ when available. Its only contribution at this order in compression is through $Q_y^2$. At ten one uses the truncated lift. In either case at any excessive positive derivative order its state projection after $Q_y^2$ vanishes. The shell bound $W^{j-6}$ below applies, one internal charge costs at most $W^{1/2}$ by the word bounds, and transferring the other to a cut-off state costs $W^{-1-9/2}$. The product is $O(W^{j-11})$ even for $j=10$. The possible larger terms from expanding the section on $\Phi$ have order zero and play no role in this order test.

Apply the vanishing equations in increasing weight. The fast projection at $j-1$ solves for $w_j$ by the gap of $\mathcal N$. All terms on the right have order less than $j/2$, even allowing equality in the weaker bound $(j-1)/2$. Indeed there is no weight $-1/2$ term and each extra derivative after the scalar commutator costs at least two weights. This gives the fast claim through $l+1$. In the slow projection at $j\le l$ the unknown part is $Q_y^2 u_j$ and the already determined $w_j$ contributes only order less than $j/2$. All positive weight terms have the same strict bound by induction, with the only possible equality on the weight-zero input excluded by (3).

If a coefficient $u$ at an excessive derivative order remains, it satisfies $Q_y^2u=0$. Its internal shell norm is $O(W^{j-6})$ at positive integral $j$. In checking this bound in the fixed splitting, terms from expanding the section on the initial state could individually cost $W^{j-9/2}$. They have order zero and never occur at an excessive order. A positive order term built on a previous center change or earlier lift coefficient already has the required saving by the [ninth lift classes](BFSS-Ninth-Lift.md#theorem-2-simultaneous-cancellation-below-ten), preserved by Taylor factors of the moving section. Testing the square with a squared annular cutoff gives $\|Q_yu\|_W=O(W^{j-7})$ by the first-order commutator bound. Both $u$ and $Q_yu$ therefore belong to the weighted space at $-17/4$ for $j\le9$. By the [weighted kernel theorem](BFSS-Weighted-Charge.md#theorem-1-exact-exterior-bound-fredholm-criterion-and-index), $Q_yu$ is a state multiple, and pairing with $\Phi$ gives zero by the cutoff cost $O(W^{j-6-1-9/2})$. Applying the same theorem again gives $u$ on the state line. Its state pairing is zero. In fact the raw slow term at this index is perpendicular by construction. All other contributions to $u_j$ use lower indices and derivative-free changes of section, or earlier right center changes, and already have the strict order bound. This proves the induction on the slow part.

Finally at weight $l+1$ the same projection onto $B\Phi$ has order strictly below $(l+1)/2$. The fast coefficient there was just estimated, and a possible $u_{l+1/2}$ is zero by reflection. The remaining terms obey the preceding counts. The center quotient of $\{d,a_l\}$ by $[h,\cdot]$ lowers order by one by [division at the two contact weights](BFSS-Ninth-Lift.md#lemma-1-division-at-nine-and-ten) and the lower-weight division used there. Thus the change at $l-1$ has order strictly below $(l-1)/2$. Its exponential preserves the strict bounds by addition. This closes the induction over $l$ and proves (2).

## 2. Moving the charge with an internal cutoff

Use $A,G,C=E+D,F,J_0$ and the two placements $[\, ,\, ]$ of [the full formula](BFSS-Full-Production.md#1-formula), retaining the direct incident summand. In particular $G=QA-kA d_3$ and $F=QC-kC d$ in unit-shell notation. Strip free extension constants and phases when counting degrees. The two placements of the outside charge are retained. The subscripts on waves below denote spectator weights with $k$ counted as one. On plane waves the two outside symbols in the stripped formula are $d(n)$ and $d_3(p,r)$.

At fixed scaled spectator position $x=kc\ne0$, insert a smooth cutoff $\eta_L=\eta(|Y|/L)$ on the internal tuple, equal to one below $L/2$ and zero above $2L$. The actual direct contribution at weight ten is the limit of
$$
       [G,C]_{\eta_L,10}+
                         [J_0,F_{10}]_{\eta_L} ,             \tag{4}
$$
where the index ten is taken in the whole product. The direct homogeneous subtraction at this weight vanishes on each radial annulus by [the parity and zero-mean computation](BFSS-Full-Production.md#4-absence-of-a-logarithm-and-evaluation).

To see that this is the prescribed cutoff limit, first combine the two actual products in the same coordinates as in [the kernel proof](BFSS-Production-Kernel.md#3-combine-the-two-taylor-coefficients-first). Integrating their common annular bump up to scale $L$ gives a smooth cutoff in the singleton near radius. One may use its profile for $\eta$. On the support of $G$ in the transition $W\asymp L$, the two radii divided by $W$ differ by $O(W^{-3})$ in oscillator moments, also with any of the required derivatives in $(W/R)^{1/2}$. Indeed the internal normal contributes its square to $|Y|^2$, and the diagonal shift has this bound by [the slice change](BFSS-Nested-Wave.md#2-passage-between-slices). Thus replacement by $\eta_L$ costs $o(1)$ by the bounded shell estimates for this product at weight ten. The state term converges absolutely. For fixed $L$ the other tube cutoffs are on their plateaux in the expansion, with the limiting inner cutoffs of $A$ still included.

Move $Q$ by formal adjunction. In spectator position this identity is modulo integrals of total spectator derivatives. Equivalently Fourier transform in $x$ after the move, taking a derivative of a coefficient to multiplication by $i q$ for the exponential $e^{-i q\cdot x}$. Terms with the two free squares cancel by (1). The defect $F$ vanishes below ten by [matching](BFSS-Matched-Breakup.md#1-subtract-before-cutting). Consequently (4) equals
$$
      [A_0+J_0,F_{10}]_{\eta_L}
                        +[A,[Q,\eta_L]C]_{10}.               \tag{5}
$$
The leading commutator is $[Q_y,\eta_L]$ at weight zero. In the first term separate the contribution $Q_y C_{10}$ to $F_{10}$. The image of $A_0+J_0$ is on the outer line with internal factor $\Xi+\Phi M(r)$, killed by $Q_y$ by [the outgoing equations](BFSS-Outgoing-Pair.md#1-expansion-and-inverse). Transferring $Q_y$ therefore cancels the $A_0,C_{10}$ flux in (5). The result is
$$
 \begin{split}
 &[A_0+J_0,F_{10}-Q_y C_{10}]_{\eta_L}\\
 &\quad+[A,[Q,\eta_L]C_{<10}]_{10}
               -[J_0,[Q_y,\eta_L]C_{10}].                  \tag{6}
 \end{split}
$$
All these moves can first be performed on compact spectator tests off zero by including their derivatives in the total derivative identity. They are coefficient identities with bounded internal support. No convergence of a separate uncut term in (6) is needed.

In the first line of (6) the leading fast operator at weight $-1/2$ vanishes in the pairing, even on an unknown coefficient at $21/2$. All remaining terms through $19/2$ of the wave agree with the binary lift by matching. The only derivative of weight one is the free spectator derivative, and any further spectator derivative in the physical charge costs at least $5/2$. By (2) the only possible degree-five term before the outside charge thus comes from the principal commutator
$$
                d(n)T_9^{[4]}-T_9^{[4]}d(n),
$$
where $[4]$ denotes order four and the left charge acts on the spectator in the target. The leading outgoing spectator action passes through $A_0+J_0$ by the spectator identity in the outgoing solution. At fixed transfer $d_3(n+q,r)$ has highest $n$-part $d(n)$. The two outside placements at degree six therefore give the difference of the two identical scalar squares $n^2/2$. This vanishes before integration.

## 3. Internal flux and the limit

The last two terms of (6) involve a shell $W\asymp L$. In the following counts use the monomials at fixed $x$ with all spectator weight factors restored except the common expansion parameter. A contribution of weight $j$ can cost $W^j$ beyond the zeroth shell estimate. The leading outgoing and direct separated waves have shell sizes $W^{9/2}$ and $W^{-9/2}$, respectively. The cutoff commutator costs $W^{-1}$. These powers account for a possible total $W^9$ at weight ten.

First take the second line's $A,E_{<10}$ flux. In addition to those powers each spectator momentum from either wave costs at least $W^{-3}$ in the normalized shell bound. Indeed at separated lift index $i$ one has the factor $W^{-3i/2}$ with the derivatives in near units, and at most $\lfloor i/2\rfloor$ such derivatives by [the separated lift](BFSS-Separated-Forces.md#theorem-1-the-whole-force-before-the-first-nonlinear-charge-equation). A new spectator momentum from shifting the plane wave costs $W^{-3}$ by the same diagonal shift estimate as above. The unshifted outgoing near exponential supplies only $r$ factors. The phase $e^{i(n-p)\cdot x}$ uses only $q$. The bounds persist at each Taylor index by [regularity in the ratio](BFSS-Nested-Wave.md#1-regularity-of-the-divided-coefficients). The commutator contributes no momentum. Thus a term with $s$ spectator momenta before the outside charge is $O(W^{9-3s})$. For $s\ge5$ it tends to zero.

For $A,D_{<10}$ use the [deep overlap bound](BFSS-Deep-Overlap.md#theorem-1-almost-nine-additional-powers). At each weight $j$ the correction costs $O(W^{j-13.5+2\epsilon})$ including moving-section Taylor factors. The total is now $O(W^{2\epsilon})$. Any spectator momentum from $A$ still saves three powers, so these terms tend to zero. For the remaining terms we can discard every contribution with more than four spectator momenta before the outside charge, as follows. Indeed through $19/2$ one has $D_j=T_j-E_j$ for the direct wave, and (2) applies to $T_j$. For $E_j$ a term with $a$ original spectator derivatives and $b$ shifts has $a\le3$ and $a+3b\le j$. The only possibility for five is $a=3,b=2$. Its original coefficient vanishes at ratio zero by [cluster decoupling](BFSS-Separated-Forces.md#4-the-limit-with-just-one-pair-at-finite-separation). At integer $j=9$ this excludes it. At $19/2$ the correction itself gains $W^{-3/2}$ in the deep overlap estimate. In fact $L$ and $1-P_L$ expand in integer powers of $1/R$ at fixed internal tuple, so a half-odd weight uses only the fast differences $V_j$ in [matching (1)–(3)](BFSS-Matched-Breakup.md#1-subtract-before-cutting). Their improved shell bound is $O(W^{j-3/2-13.5+2\epsilon})$, and Taylor expansion of the moving projection preserves the gain. This disposes of the remaining half step.

Finally $J_0$ costs $O(W^{-9/2+\delta})$ for arbitrarily small $\delta>0$ by the outgoing construction. Its flux against $D_{10}$ tends to zero by deep overlap. Against $E_{10}$ with $s$ spectator momenta the cost is $O(W^{\delta-3s})$ by the separated count. This disposes of every degree above five in (6).

For precision about the passage to momentum space, all spectator position coefficients after stripping the exponential have the form $|x|^{-m}$ times a smooth angular tensor with the complementary number of momentum factors, as in [the Fourier rules](BFSS-Production-Kernel.md#2-the-internal-and-state-terms). Work first with these coefficients on $x\ne0$. Adjoining a total derivative in the moving identity means differentiating both the coefficient and the exponential, so it produces a transfer factor and never an extra power of $n$. The homogeneous finite parts commute with this rule up to distributions at $x=0$. Their transforms are polynomials of total degree at most two by scaling, harmless for the degree bound. At $m=0$ a constant Fourier delta can be ignored off zero transfer. All the estimates for the terms tending to zero hold with fixed spectator direction derivatives and hence also after Fourier transformation away from zero. Alternatively the angular spaces are finite dimensional by rotation covariance with bounded polynomial orders and finite spin spaces, allowing the testing charge to transform too.

At each cutoff the retained terms in (6) may diverge individually. Their sum has a limit by (4), with the same interpretation modulo (1). To check the degree statement in this limit even at polar coefficients, work with formal polynomial symbols of bounded degree in $n,r$, clearing the one possible $r^2$ denominator, and with the finite span of homogeneous transfer transforms just described. The subspace represented by degree at most five in $n$ modulo (1) is closed in this finite-dimensional space after adding the finite span of the total-derivative relations used above. More explicitly, every such derivative relation after Fourier transformation is zero up to the polynomial contacts already counted, and the free-square difference is a polynomial multiple of (1). Keep all these multiples with the bounded degrees and transfer functions arising before taking the limit. Their sum with the space of low-degree representatives is again finite dimensional and closed. The original coefficient limit exists termwise on the stripped symbols by the shell bounds in [the coefficient proof](BFSS-Full-Production.md#3-convergence-of-the-coefficient-formula), with the direct homogeneous subtraction zero as above. This proves the representation without dividing by $q^2$. Separating the rational, square-root and logarithmic factors respects the identity because (1) is polynomial. This proves Theorem 1. $\square$
