# One four-output gate for every complex dimension

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Paths and pure returns](2026-12-26-external.md) · [List conventions](2026-12-26-all-paired.md#the-gate-and-the-criterion) · [Integer checks](check_four_vector.py)

## The experiment

Let $\alpha>1$ be the real root of
$$
                      X^3-2X^2-1=0.
$$
Put $K=\mathbb Q(\alpha)$, $\mathcal O=\mathbb Z[\alpha]$ and choose either nonreal embedding $\tau$. This is a mixed cubic field by the rational root test and the signs at the two critical points. Its unit $\alpha$ has norm one. Put $\beta=|\tau\alpha|^2=\alpha^{-1}$, so
$$
                      2\beta+\beta^3=1.                           \tag{1}
$$
For $d\ge1$ let $S$ cycle the standard basis of $\mathbb Z^d$ and let $R$ negate the first basis vector, fixing the others. Define
$$
 D=\alpha S,\qquad U=\alpha^3R,\qquad
      (X,Y)\longmapsto\big(D(X+Y),D(X-Y),UX,UY\big).              \tag{2}
$$
Products act on the left. Every operation uses integers in the power basis. The matrices do not commute for $d\ge2$. The only probabilities assumed are nonnegative normalized readings of actual lists, with permutation symmetry, zero padding, and preservation of the total on the operated entries and of every outside reading. No score or a priori rule for individual labels is used.

**Theorem 1 (vectors).** On $\mathcal O^d$ there is exactly one rule on all lists. An occurrence $x$ receives
$$
                  \frac{\|\tau x\|_2^2}{\sum_y\|\tau y\|_2^2},
$$
where the denominator counts multiplicities. The same formula is forced on every descendant of every nonzero starting list even if the experiment is confined to those descendants.

**Theorem 2 (matrices).** Apply the same gate simultaneously to the columns of $d$ by $r$ matrices over $\mathcal O$, $1\le r\le d$. Start with the **single** label $X_0$ consisting of the first $r$ columns of $I_d$. Assignments on its descendants are in bijection with complex positive semidefinite Hermitian $r$ by $r$ matrices $\rho$ of trace one. On **every** descendant the probability of each occurrence $X$ is
$$
              \operatorname{Tr}\big(\rho\,(\tau X)^*(\tau X)\big). \tag{3}
$$
In particular $r=d$ gives all density matrices in that dimension from one identity label. There are no additional assignments that depend on how the list was prepared.

## The conserved forms

Write $s=\operatorname{lcm}(d,2)$. The exact matrix identity
$$
                              U^s=D^{3s}                          \tag{4}
$$
copies a pure occurrence along the other branch of a split. The [pure path test](2026-12-26-external.md#a-gate-test-using-just-one-starting-label) applies. From each nonzero list $B$ the probability assignment on its descendants extracts a positive semidefinite form $H_B$ on its rational invariant span, extended to the reals, normalized on $B$ and satisfying
$$
                              H=2H\circ D+H\circ U.                \tag{5}
$$
Here (5) refers to readings on one label. The whole gate preserves the sum by the parallelogram identity.

The rational algebra of $D,U$ is $M_d(K)$ acting on the left. Indeed $D^d=\alpha^d I$ generates the scalar field since the positive unit $\alpha^d>1$ cannot be rational and the field degree is prime. Thus $S,R$ belong to the algebra. The projection $(I-R)/2$ and left and right cyclic shifts of it give every matrix unit. Consequently every nonzero vector generates the entire vector space, and $X_0$ generates the entire matrix space. The span on any list is unchanged by (2), since $U$ is invertible and its inverse belongs to the algebra.

We compute all positive semidefinite solutions of (5) on the full matrix space, also allowing $r=1$. In real coordinates the labels live in
$$
             M_{d,r}(\mathbb R)\ \oplus\ M_{d,r}(\mathbb C)
$$
using the real place and $\tau$. On the first summand iteration gives $H(x)\ge2^d\alpha^{2d}H(x)$ since $S^d=I$. Thus this summand is in the kernel, including all cross terms by positivity.

On the second summand, write $\omega=\tau\alpha/|\tau\alpha|$. Equation (5) expresses $H$ as the convex combination with weights $2\beta,\beta^3$ of its transforms under $\omega S$ and $\omega^3R$. These orthogonal changes of variables preserve the Hilbert–Schmidt norm of a real symmetric form. Equality in the strictly convex squared norm implies that both transforms equal $H$. Invariance under $(\omega S)^d=\omega^d I$ makes the form Hermitian. Indeed $\omega^d$ is nonreal, since $\alpha^d$ generates $K$ and $\tau$ is nonreal. A real symmetric operator commuting with this scalar rotation commutes with multiplication by $i$.

Remove the scalar phases. Invariance under $R$ and its cyclic conjugates kills all cross terms between rows by changing one sign at a time. Invariance under $S$ makes the Hermitian forms on the rows equal. This is exactly (3), initially without the trace normalization. Positivity of $H$ is equivalent to positivity of $\rho$, and conversely (1) verifies (5) for every such matrix. When $r=1$ there is just one ray. Normalization on each list proves Theorem 1. In Theorem 2 normalization at $X_0$ means $\operatorname{Tr}\rho=1$.

We still have to show that a rule gives **one and the same form** at later lists. Knowing the allowed readings separately at every list would leave that question open.

## When two operands cannot change a reading on the remaining space

The following argument works for any gate of [Theorem 2 on returns](2026-12-26-external.md#a-gate-test-using-just-one-starting-label). At an edge $B\to B'$ let $N$ be the rational invariant span of the untouched entries. Then
$$
                        H_B|_N=H_{B'}|_N.                         \tag{6}
$$
Indeed use only these entries and fresh zeros in the [presentations](2026-12-26-external.md#presentations-at-a-given-number-of-mixed-steps) of $tx$ for $x$ in the integer span of all words on them. The independent operation on the two other positions can be performed before or after the entire presentation. The outputs being read are untouched by it. Thus all the corresponding $w(tx)$ agree. Use the same sums at the $j$-th mixed step, then take limits and polarize. This proves (6) even if the unchanged entries themselves do not determine a form from their initial readings.

Suppose now $U$ is invertible. If deleting any two occurrences from a list still leaves the full invariant span $M$, this property persists forever. Equivalently every proper invariant subspace of $M$ misses at least three occurrences. The number missed cannot decrease, because the two pure outputs preserve the membership tests of the two parents. Thus (6) forces a single form on this list and all descendants.

## The two orders of the first split

From $X_0$ every first effective step, up to zeros and permutations, gives one of
$$
                  (A,A,UX_0),\qquad (A,-A,UX_0),\qquad A=DX_0.
$$
Each of the three entries generates the whole matrix space since $D,U$ are invertible in the algebra. Hence each of these lists carries just one form throughout its descendants by (6).

The two lists have a common descendant. On the differing entry use $(0,Z)$, giving opposite copies $DZ,-DZ$ and the pure output $UZ$. Repeat on the pure output for $s$ steps. All side branches now agree as multisets, and only the entry $\pm U^s A$ differs. On the first, common $A$ follow the mixed path through $3s-1$ ordinary splits. At the last split use $(0,Z)$ in the list with $+U^s A$ and $(Z,0)$ in the list with $-U^s A$. The two new mixed entries are respectively an opposite pair and two positive copies of $D^{3s}A$. By (4) each list has the same combined three entries, two copies of $U^s A$ and one of $-U^s A$. The other outputs are identical. Equality of the extracted form at this common descendant proves equality on the two branches. Its trace is one since both first lists have total one and (5) gives $H(X_0)=1$.

Conversely (3) preserves all list requirements for every density matrix by (5). Such a rule extracts exactly its own form. In the stopped sums for an arbitrary integer combination $x$ of word labels every displayed $w(tx)$ equals $H(tx)$. The mass of paths missing a further mixed step is zero since $H(U^j z)=\beta^{3j}H(z)$. Thus those sums equal $H(x)$ for all sufficiently large cutoffs. The combinations span the whole matrix space, proving injectivity by polarization. This proves Theorem 2. $\square$

## One finite experiment and a sharp order of growth

**Theorem 3.** In Theorem 2 all entries of $\rho$ can be recovered from one final list using at most $9d^2+9d+1$ applications of (2). Any fixed experiment that identifies every $\rho$, even if it records every intermediate probability, needs at least $r^2-1$ applications. In particular the order is sharp for $r=d$.

Each gate adds at most one real linear functional of the unknown Hermitian matrix to the span of the readings seen so far. The pure readings are $\beta^3$ times the two old readings. The mixed sum is $2\beta$ times their sum, leaving just the difference. At the start there is only trace. If the final span including trace has dimension below $r^2$, perturb $I_r/r$ by both signs of a small nonzero Hermitian matrix orthogonal to that span. These two density matrices agree on the entire record. This proves the lower bound.

For the construction write $z=\tau\alpha$, $N=2d(d+1)$ and choose the least $m$ with $2^m\ge N+1$. Grow the mixed branches from $X_0$ through $m$ splits, keeping the pure branches as spectators. This gives $2^m$ copies of $A=D^m X_0$. Reserve $N$ as reference entries and use one more as a source. Write $Z=S^m X_0$, still a list of distinct coordinate columns.

We need one entry $W A$ for each of the following words, with $0\le b<d$ and $e=0,1$.
$$
 \begin{array}{ll}
 D^{d+b+ed}, &P=S^b,\qquad h=d+b+ed,\\
 D^k U D^{d-k+b+ed}\quad (1\le k\le d),
     &P=S^k R S^{-k} S^b,\qquad h=d+b+ed+3 .
 \end{array}                                                     \tag{7}
$$
Here $W=\alpha^h P$. Interfere each such entry with a separate reference $A$ using (2), leaving all outputs untouched thereafter. The two mixed probabilities differ by
$$
               4\beta^{m+1}\operatorname{Re}
                  \left(z^h\operatorname{Tr}(\rho Z^* P Z)\right).
$$
The two choices of $e$ determine the full complex trace because $z^d$ is nonreal. Subtracting the trace for each reflected shift from that for the plain shift and dividing by two gives the traces for $E_{ii}S^b$ with every $i,b$. These matrices run through every matrix unit. Their compressions by $Z$ include every $r$ by $r$ matrix unit, as required.

Here is how to supply (7) without paying a separate linear cost per word. On the source, successively split $D^j A$ for $0\le j<3d$. Keep one mixed copy at each depth aside and continue with the other. This supplies the first line and also $UD^j A$ for every such $j$. From each of these pure outputs do $d$ successive splits, again keeping one mixed copy at each depth. This supplies the second line since $0\le d-k+b+ed\le3d-2$, and for fixed $k$ the indices $d-k+b+ed$ are distinct. This uses $2^m-1$, $3d$, $3d^2$ and $N$ gates in the four stages. The asserted bound follows. All labels are read in one list, and any accidental equalities just give identical probabilities by symmetry. $\square$

## Scope

The restriction $r\le d$ concerns the single initial label. For arbitrary $r$, start with three copies of each $E_{1j}$, the elementary matrices for $1\le j\le r$. The deletion property holds immediately. Formula (3) divided by three then gives the same bijection with trace-one matrices, with neither a first-step issue nor a bound on $r$.

This construction changes the label space and fixes one particular cubic order. It leaves intact the [universal six-output result for scalar gates on arbitrary mixed cubic orders](2026-12-26-six-upper.md#the-result). It does not settle the minimum over all vector gate designs. The mechanism that transfers to other problems is (6), which recovers every quadratic cross term from spectator *experiments*.
