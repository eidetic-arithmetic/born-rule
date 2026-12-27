# A sharp relative stability theorem for the Born law

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

27 December 2026 · [The gate and exact theorem](2026-12-26-three-sharp.md#the-gate-and-its-minimum) · [Absolute errors](stability.md#the-test-and-the-answer) · [Circuit checks](check_relative.py)

An arbitrarily small **absolute** error allows a probability arbitrarily close to the opposite of the Born reading on two scalar entries. With **relative** errors on the full list comparisons the worst error on $n\ge2$ entries is
$$
                         \Theta_d\big(\min(1,\delta\log n)\big).
$$
There is no dependence on the arithmetic height of the labels or on the circuit that made the list.

## The experiment and the bounds

Write $\theta>1$ for the root of $\theta^3=\theta^2+1$, $K=\mathbb Q(\theta)$, $\mathcal O=\mathbb Z[\theta]$, and use the real embedding $\sigma$ and a nonreal embedding $\tau$. Take the [standard gate](2026-12-26-three-sharp.md#the-gate-and-its-minimum) on $\mathcal O^d$,
$$
 G(x,y)=(aSx+bRy,\ bSx+aRy,\ c(Sx-Ry)),\qquad
       (a,b,c)=(\theta^3,-\theta^2,\theta^4),
$$
where $S$ cycles the coordinates and $R$ changes the first sign. Put $|x|=\|\tau x\|$ for a label. For complex matrices use the operator norm unless indicated otherwise.

Keep the probability, permutation and null-padding conventions on actual lists. One can work just on forward descendants of **any one nonzero list**. Across one gate require that each of the following quantities is multiplied by a factor in $[e^{-\delta},e^\delta]$.

* The mass of the two inputs compared with the mass of all three outputs.
* Each individual untouched probability.

In particular a zero quantity stays zero. These assumptions concern the full comparisons, including each spectator. We do not assume the same tolerance for a whole parallel circuit. Relative error on a single combined total alone is a different question.

**Theorem 1.** There are effective constants $C,\delta_0>0$ depending only on $d$ with the following properties for $0<\delta\le\delta_0$. In every list each nonzero occurrence has positive probability. For any two such occurrences,
$$
 \left|\log\frac{p(y)}{p(x)}-\log\frac{|y|^2}{|x|^2}\right|
 \ \le\ C\delta\left(1+\left|\log\frac{|y|}{|x|}\right|\right).       \tag{1}
$$
For a list with $n$ nonzero entries and Born distribution $p^*$ this implies
$$
                  \|p-p^*\|_{\rm TV}\le C\min(1,\delta\log n)        \tag{2}
$$
after increasing $C$. For every $n\ge2$ a rule on **all** lists and a length-$n$ example attain the order in (2). The rule can even pass the relative block and spectator comparisons on arbitrary parallel layers. For every $\delta>0$ and every fixed nonzero preparation the supremum over all descendants can still be one.

The proof separates three issues. A finite set of readings determines a bounded Hermitian matrix to linear accuracy, even in the presence of arbitrary other labels. An arithmetic division with bounded digits gives a rough comparison between two arbitrary probabilities. Finally one can choose those digits to expand a **whole complex matrix** taking one marked vector to the other. Transporting the Hermitian matrices down the expansion sums the errors in a geometric series.

## A fixed number of active inputs

Choose $l=1$ or $2$ occurrences in any list, with total mass $m$. During any fixed circuit on these occurrences and fresh zeros keep all other entries untouched. Total active mass changes by a factor at most $e^\delta$ in either direction at each step, by summing the individual comparisons within the active list. If $m=0$ all ensuing active readings vanish.

Take the formal matrix start $B$ of $l$ consecutive $d$-row blocks of $I_{ld}$. Each occurrence $D$ in an ensuing formal list is a $d$ by $ld$ matrix. Its actual label is obtained by multiplying $D$ by the stacked active inputs. Read the actual probabilities, with the same passive part of the list, on these formal descendants. This gives all required list identifications in the formal experiment. Additional identifications under evaluation do no harm.

We need two facts about any fixed finite collection of these circuits, uniformly in the active and passive labels.

1. Given any $\eta>0$, for all sufficiently small $\delta$ the readings on the specified occurrences are within $\eta m$ of
   $$
                 \operatorname{tr}\big(H(\tau D)^*\tau D\big)       \tag{3}
   $$
   for a common $H\ge0$ of trace $m$.
2. There is a **fixed** choice of a Hermitian $H=H(B;\text{current list and slots})$, of norm $O_d(m)$, for which (3) holds with error $O(\delta m)$ on every fixed finite collection. The implicit constant can depend on the collection. Here $H$ need not be positive. It is obtained by a fixed linear combination of finitely many readings.

For the first fact divide by $m>0$ and pass to a diagonal limit on the countable formal experiment as $\delta\to0$. Each fixed-depth active total tends to one. The exact [matrix theorem](2026-12-26-three-sharp.md#the-gate-and-its-minimum) gives (3). This compactness argument is effective. Use finite-depth inequalities with a rational multiplicative tolerance decreasing to one, and test whether every feasible assignment is within the desired tolerance of such a matrix on the indicated occurrences. These are real closed field tests with algebraic coefficients. Nontermination gives the same contradictory diagonal limit, using a strictly smaller target accuracy if needed.

### Signed laws and a contraction

For the second fact use first only **linear** identities. Drop positivity and normalization from the exact formal experiment. Retain nulls, list identifications and the exact spectator and operated totals. Every such real signed law is evaluation of a polynomial $F$ of degree at most three on the rational matrix space, in rational lattice coordinates with real coefficients, vanishing at zero. Here are the parts of the exact argument needed for this assertion.

* The [duplicate scalar column](2026-12-26-three-sharp.md#getting-scalar-copies-from-two-noncommuting-rotations) compares any two histories giving the same label by placing them on identical copies inside a common list. It uses only linear identities. Thus readings give a function of the reachable label.
* The [simultaneous construction](2026-12-26-three-sharp.md#one-functional-equation-on-an-entire-lattice) extends this function to the additive group of reachable labels. Its rational span is the full matrix space, since powers of the scalar unit, sign changes and shifts generate all row operators over $K$ and the rows of $B$ span $K^{ld}$. With $G_i$ denoting the three outputs the extension satisfies
  $$
                       F(x)+F(y)=\sum_i F(G_i(x,y)).
  $$
  The four differences in [the degree argument](2026-12-26-three-sharp.md#why-the-weights-are-quadratic) give the degree bound, before any use of positivity. Polynomial identities then extend to the rational space.
* Conversely these polynomial identities and $F(0)=0$ give a signed law. Evaluation is injective. Indeed for any point $z$ of the additive group, all products of $z$ with sufficiently long words of the scalar splitting column are reachable. Summing their evaluations recovers $F(z)$, and the group is Zariski dense.

Let $\mathcal V$ be this finite-dimensional polynomial space. Twice splitting in the second slot gives
$$
        F(z)=\sum_{j=4}^8 b_j F((-\theta)^j z),\qquad
        (b_4,\ldots,b_8)=(1,2,3,2,1).
$$
The operator $F(z)\mapsto F(-\theta z)$ preserves $\mathcal V$ and is diagonalizable over $\mathbb C$. In embedding coordinates its eigenvalues $u$ are products of one to three conjugates of $-\theta$. They must satisfy $\sum b_j u^j=1$. Put $\nu=|\tau\theta|^2=\theta^{-1}$. The identity $\sum b_j\nu^j=1$ rules out $|u|<\nu$, and equality of moduli forces $u=\nu$ by the consecutive exponents. A product with $\nu<|u|<1$ could only be a single nonreal factor, since the moduli of the factors are $\theta,\theta^{-1/2},\theta^{-1/2}$. This is impossible by conjugating to $-\theta$, where the sum is $(1-\theta^4)^2\ne1$.

The eigenspace for $\nu$ consists of Hermitian forms at the marked place. Indeed only products of one nonreal factor and its conjugate give this eigenvalue. The gate identity on one nonzero input gives invariance under $S$ and $R$ separately. Their conjugate sign changes and shifts give exactly (3) with arbitrary Hermitian $H$. On the complementary invariant summand every eigenvalue of
$$
                      T F(z)=F(\theta^6 z)
$$
has modulus at least one, so inverse powers there are uniformly bounded.

Choose finitely many forward probes determining $F\in\mathcal V$ by injectivity, and a linear left inverse. For the measured probe readings let $\widehat F$ denote the result of this reconstruction. Its norm is $O_d(m)$. On every fixed finite collection of circuits the measured readings agree with $\widehat F$ to $O(\delta m)$. Indeed each asserted exact linear identity between a reading and the probes is a **finite** linear combination of the defining equations of signed laws. Otherwise on the vector space of finitely supported rows there is a linear functional killing all defining rows and nonzero on this identity. Its coordinates would give a violating signed law. Each row in a finite certificate has residual $O(\delta m)$ by the fixed-depth bound. The probes, inverse and certificates can all be found by algebraic linear algebra and enumeration.

Split each active entry by the two-level scalar column and retain one copy with exponent 6 for the next active experiment. All other entries become passive. Its mass $m'$ satisfies $m'\le e^{O_d(\delta)}m/3$ since there are three identical copies present together. The new probes are also fixed circuits in the old experiment, with their formal labels multiplied by $\theta^6$. Hence
$$
                      \widehat F'=T\widehat F+O_d(\delta m).
$$
Iterate for sufficiently small $\delta$ so that the active mass at least halves at each step. On the complementary summand solve backwards using the bounded inverse powers. The terminal norm tends to zero and the errors sum to $O_d(\delta m)$. Thus dropping that summand costs $O_d(\delta m)$. The Hermitian part is our fixed $H$. This proves the second fact.

A consequence used below is a transport rule. If a fixed circuit leaves $l$ selected outputs whose stacked labels are obtained by a matrix $P$ from the old inputs, make just these outputs active. Then
$$
              H_{\rm new}=(\tau P)H(\tau P)^*+O_P(\delta m).       \tag{4}
$$
Indeed the new probes after this circuit have formal labels $DP$. Apply the second fact and the same linear reconstruction. Here and below the subscript on an error can include the chosen realization of the matrix.

## Making bounded operations on two labels

For any fixed finite set of $T\in 2M_d(\mathcal O)$ and fixed positive even $k$ one can produce the following two selected outputs from $(x,y)$,
$$
                  (h\theta^k x,\ h(y-Tx)),\qquad h=\theta^b,       \tag{5}
$$
with $b$ sufficiently large and even. The first output has a circuit using only the first input and zeros, with a copy reserved for the other calculation. More precisely it can be produced and put aside before using $y$ at all.

Here is a circuit justification. Each $2E_{ij}$ is a difference of two signed permutations generated by $S,R$, by conjugating $I-R$ and shifting. Split words give these permutations up to a signed unit power, and the scalar column can append any sufficiently large exponent $j$ with sign $(-1)^j$ by using 4 and 5. To see the padding explicitly, write each required matrix coefficient as a sum of signed powers $\theta^i$ times signed permutations. Make as many equal copies as needed with scalar $\theta^{6m}$ by $m$ splittings with the exponent-6 positions. Apply each chosen permutation by its fixed word of individual split branches. For the selected second output feed the terms into the full difference tree of [the simultaneous construction](2026-12-26-three-sharp.md#one-functional-equation-on-an-entire-lattice), of some fixed depth $D$. Its common positive multiplier is $\theta^{(6d+1)D}$. Choose the padding on each leaf to reach exponent $b+i$ including this multiplier. Put each padded term in a slot of the correct sign, reserving enough of both signs and filling empty slots with zeros. For the first output use a separate copy and append exponent $b+k-6m$. All these choices are possible for sufficiently large even $b$. The same construction gives
$$
       (hv,\ h(2u+jv))\quad(j=0,1)
$$
from $(v,u)$, or $(hv,hjv)$ from $v$ alone for $j=2,3$. In all cases the first output can be put aside first.

In (5) that first probability therefore satisfies
$$
                p'(h\theta^k x)=|\tau(h\theta^k)|^2\,p(x)
                                     (1+O(\delta)).                 \tag{6}
$$
Indeed apply (3) with linear error to the circuit from $x$ alone, for which $\operatorname{tr}H=p(x)+O(\delta p(x))$, then use the individual spectator comparison during the remaining gates. The error is relative to $p(x)$ even if $y$ carries almost all the mass. The same fact holds for $hv$ above.

## A finite comparison before a uniform one

For any **fixed** nonzero labels $x,y$ there is a finite constant $C_{x,y}$ such that
$$
                      p(sy)\le C_{x,y}\,p(sx)                      \tag{7}
$$
whenever they occur together up to a common nonzero scalar $s\in K$ making the labels integral. The smallness threshold for $\delta$ is **independent** of $x,y,s$. We need this independence because the constant will only be used at the end of an arbitrarily long iteration.

First, from a single $v$ and any positive integer $N$ produce a label $\theta^e Nv$ with probability at least $c_N p(v)$ for some $c_N>0$. The exponent can be any sufficiently large even integer at the cost of allowing $c_N$ to depend also on that exponent. For $N=1$ use scalar splitting. Otherwise start with the leading two binary digits, using the circuit for $(hv,hjv)$, $j=2,3$. For $p(v)>0$ the square root of the ratio of the second reading to the first is at least $7/4$ by the one-input estimate. Retain this ratio bound while adjoining each further digit by the circuit for $(hv,h(2u+jv))$.

In detail, if $r=\sqrt{p(u)/p(v)}\ge7/4$ before a digit step, the new ratio of square roots is at least
$$
                       \frac{2r-1-.01(1+r)}{1.01}\ge7/4 .
$$
For the numerator use the first, positive version of (3). The square roots of the model readings are Hilbert space norms of $(\tau D)H^{1/2}$ in the Hilbert–Schmidt norm. Apply the reverse triangle inequality, then use $|\sqrt a-\sqrt b|\le\sqrt{|a-b|}$ to pass to the actual readings. The absolute error divided by $|\tau h|$ can be made at most $.01(\sqrt{p(v)}+\sqrt{p(u)})$, since these are fixed circuits. The denominator uses the relative first-output estimate. That estimate also bounds the first probability below by a fixed positive factor times the preceding first probability at each step. This proves the assertion for the second output. Append additional even scalar exponents by fixed blocks of exponents 4 and 6, each keeping at least a fixed positive fraction by the one-input estimate.

Now take $N>0$ with $Ny=T x$ for some $T\in 2M_d(\mathcal O)$, by using one nonzero coordinate of $x$ and clearing denominators. Run the construction just given on $sy$ and the bounded operations construction for $\theta^e T(sx)$ on $sx$, with a common sufficiently large even $e$. The two labels agree. The latter circuit can use as many gates as needed. Its entire active mass is at most a finite multiple of $p(sx)$, by the per-step relative bound. Running the circuits separately within the same list changes the other readings by at most finite multiplicative factors. Equal simultaneous labels have equal readings, proving (7). In particular nonzero labels have positive readings by comparing to one of positive mass. No lower bound uniform in $N$ was needed.

### Bounded matrix digits

Take $0<|y|\le |x|$ and a complex $d$ by $d$ matrix $U_0$ of norm at most one taking $\tau x$ to $\tau y$. Choose even $k$ with $\lambda=|z|\le1/4$ for $z=\tau(\theta^k)$. There is a fixed finite set of $T\in 2M_d(\mathcal O)$ whose marked matrices have norm at most $1+\lambda$ and approximate the whole closed unit ball to within $\lambda$. Indeed $\tau(2\mathcal O)$ contains arbitrarily fine plane lattices by multiplication by powers of the contracting unit. A finite net can be found effectively. Iterate
$$
       U_{i+1}=z^{-1}(U_i-\tau T_i),\qquad
       y_{i+1}=\theta^{-k}(y_i-T_i x),\qquad y_0=y,                \tag{8}
$$
choosing such a digit each time. Then $\|U_i\|\le1$ and $\tau y_i=U_i\tau x$. Only **finitely many** $y_i$ occur for these fixed initial labels. They are integral since $\theta$ is a unit, bounded at $\tau$, and bounded at $\sigma$ by the strict contraction $\theta^{-k}$ there and the finite digit set. Use discreteness in the full Minkowski embedding. This is where division in the real place works together with approximation in the complex place, as in the [short sums lemma](2026-12-26-difference-gates.md#small-elements-as-short-sums-of-products).

Realize (8) physically by (5), always using the same sufficiently large $h$. The pair at step $i$ is $(s_i x,s_i y_i)$ with $s_i=(h\theta^k)^i$. Write $p_i$ for its first probability and $r_i$ for the square root of the ratio of second to first. Include a zero second entry with reading zero when necessary. By (7) and finiteness of the remainders the $r_i$ are bounded by some constant depending on the initial labels.

As for the binary step, the positive version of (3) gives
$$
             r_i\le 1.25+.01(1+r_i)+1.01\,\lambda r_{i+1}.        \tag{9}
$$
Indeed use the triangle inequality for $y_i=(y_i-T_i x)+T_i x$ in the model on the two formal inputs, with their common scale. Use $\|\tau T_i\|\le1.25$, the small square-root error for the second output divided by $|\tau h|$, and (6) for the new first probability. All circuits belong to a fixed finite family. Iterating (9) backwards kills the bounded terminal term and yields **$r_i\le2$ uniformly**.

## Transport down the expansion

Normalize the Hermitian matrix of (3) at step $i$ by $J_i=H_i/p_i$. By the uniform ratio bound these matrices are bounded in norm by a constant depending only on $d$. Put
$$
           L_i=\begin{pmatrix}I&0\\ \tau T_i&zI\end{pmatrix},
           \qquad B_i=\begin{pmatrix}-U_i&I\end{pmatrix}.
$$
The marked stacked transformation of (5) is $\tau(h\theta^k)L_i^{-1}$. Equations (4) and (6) therefore give
$$
             J_i=L_i J_{i+1}L_i^*+O_d(\delta),\qquad
             B_i L_i=z B_{i+1}.                                  \tag{10}
$$
Every consecutive product $L_i\cdots L_{j-1}$ has norm bounded independently of its length. Its lower left block is $U_i-z^{j-i}U_j$ and its lower right block is $z^{j-i}I$. Multiply the first identity of (10) on the left by $B_i$ and iterate. At distance $s$ the error is $O_d(\lambda^s\delta)$ and the terminal term is $O_d(\lambda^s)$. Thus $B_0 J_0=O_d(\delta)$.

Writing $J=J_0$ in blocks and using Hermitian symmetry gives $J_{22}=U_0 J_{11} U_0^*+O_d(\delta)$. Choose $U_0$ to be $|y|/|x|$ times a unitary taking $\tau x/|x|$ to $\tau y/|y|$. The trace of $J_{11}$ is $1+O_d(\delta)$ and that of $J_{22}$ is $p(y)/p(x)+O_d(\delta)$ by (3). Consequently
$$
                      \frac{p(y)}{p(x)}
                         =\frac{|y|^2}{|x|^2}+O_d(\delta)
                         \quad (0<|y|\le |x|).                      \tag{11}
$$

To get (1), put $\gamma=|\tau a|<1$. Repeatedly split the larger occurrence $x$ to its first daughter $aSx$, retaining all other outputs and leaving $y$ untouched, until $\gamma< |y|/(\gamma^j|x|)\le1$. At each step the daughter probability is $\gamma^2(1+O_d(\delta))$ times its parent's by (3) on one input. The other selected probability changes by at most $e^{\pm\delta}$ in the multiplicative sense. Use (11) at the end, where it gives a logarithmic error $O_d(\delta)$ for sufficiently small $\delta$. Summing the log errors over $j+1=O(1+|\log(|y|/|x|)|)$ steps proves (1).

## Size of a list and sharpness

Let $q_i=p^*_i$ on the $n$ nonzero entries. Scale the measured weights to $w_i$ so that one with maximal $q_i$ agrees exactly. By (1) for $\eta=C\delta<1$,
$$
          \sum_i |w_i-q_i|
            \le e^\eta \sum_i q_i^{\,1-\eta}-1
            \le e^\eta n^\eta-1.
$$
Normalizing costs at most this sum again in $\ell^1$. This gives (2) for $n\ge2$ by also using the trivial bound one. For a single nonzero entry there is no error.

For sharpness use the global normalized weights
$$
                         |x|^{2(1+t)},\qquad t=\delta/\log 6 .
$$
For each gate the unnormalized sum of weights changes by a factor between $3^{-t}$ and $2^t$, by ordinary losslessness and the power mean inequality. The same bounds hold for any number of parallel blocks together with spectators. After normalization every block and spectator meets the required tolerance. Compare one entry of size $\lceil\sqrt{2(n-1)}\rceil$ with $n-1$ entries of size one, all on the first coordinate. The Born odds of the large entry against the others lie between 2 and 6. The odds are multiplied by at least $n^t$, giving a probability increase $\gg\min(1,\delta\log n)$. The log ratio error in (1) also grows linearly in the log size ratio for this example.

Finally from any nonzero start keep one nonzero leaf reached after $j$ first-daughter splits. Refine every other occurrence through $m$ full generations. The sum of the other unnormalized weights tends to zero as $m$ grows, since their total squared norm is fixed and each marked norm contracts geometrically. Thus the selected reading tends to one for each $j$, whereas its Born mass tends to zero with $j$. This proves Theorem 1. $\square$

## When the apparatus remembers the circuit

**Theorem 2.** The same estimates hold for the [history convention](causal-histories.md#experiment-and-result). Impose the same two relative comparisons at every step, equality of identical labels present together, and invariance under interchanging independent operations with their continuations. Retain the probability and zero conventions. There is no identification of histories merely because the final lists agree.

Here are the details of the changes. Work first at any history with **two disjoint identical copies** of the active tuple present together. Use one for the readings and reserve the second. The two facts about fixed circuits still hold. The only missing linear identities in their proofs concern equal labels in different continuations. Given two fixed circuits on the first copy with the same formal output label, run a fixed circuit giving that label on the second copy alongside either circuit on the first. The two marked outputs agree in the simultaneous list. By running either circuit first and using the spectator inequalities during the other, the original readings on the first copy are within multiplicative factors $e^{\pm O(\delta)}$ of the same reading on the second. In particular each fixed identity has residual $O(\delta m)$. This is the [duplicate comparison](causal-histories.md#a-transfer-for-arbitrary-gates) applied directly to approximate readings. Equivalently use formal circuit occurrences as the variables for the signed-law argument and add equality rows for occurrences of a common formal label. The exact signed laws are unchanged and each finite certificate still works. In the positivity argument the limiting normalized readings obey the same exact identifications.

Whenever the proof keeps selected outputs as the next active tuple, run the same step also on the other copy, providing new twins. This includes the repeated exponent-6 restriction in the linear estimate and every use of (4). For any fixed subsequent probes on the first copy one can postpone the second copy's operations until after the probes. They change those readings by a factor $e^{\pm O(\delta)}$, so the error remains $O(\delta m)$. In the exponent-6 step the mass still at least halves for small $\delta$. Thus the linear estimate and transport hold. The protected first outputs still satisfy (6) by the individual relative comparisons.

In particular (7) holds for a pair with a twin, using duplicated steps for the binary construction as well. If either selected probability is positive, both are. All of (8)–(11) and the final rescaling now work for such a pair by the same duplicated steps. Only a fixed number of gates per step is needed in each infinite iteration.

For two arbitrary nonzero occurrences apply the [fixed scalar column with duplicates](2026-12-26-three-sharp.md#getting-scalar-copies-from-two-noncommuting-rotations) to each. It produces indexed scaled pairs $(s x,s y)$, each having a disjoint twin with exactly the same nonzero scalar. For each original input, the sum on its copies agrees with its original reading up to $e^{\pm O_d(\delta)}$ by the fixed length of the circuit. At each index either both readings are zero or the ratio estimate (1) holds with the **same** size ratio $|y|/|x|$. Sum the bounds and use the two sum comparisons. This gives (1) whenever one original reading is positive and forces the other positive as well. Comparing with an occurrence of positive mass proves positivity throughout. The proof of (2) is unchanged. The examples already ignore history. $\square$

[Matched generations](matched-generations.md#experiment-and-conclusions) subsequently recover the sharp total variation bound from **relative aggregate tests alone**, even with memory. The individual conclusions differ for light entries. In (6) the error on a reserved branch must stay small relative to that branch even when the other active input has much greater mass. An estimate relative to the sum in that step would lose the preliminary comparison (7) or the uniform iteration (9).
