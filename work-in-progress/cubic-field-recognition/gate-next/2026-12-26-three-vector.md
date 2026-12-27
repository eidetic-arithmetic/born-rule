# Three outputs suffice in every complex dimension, and two cannot suffice

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Four outputs and a finite experiment](2026-12-26-four-vector.md) · [Scalar three-output theorem](2026-12-26-three-test.md#classification-of-individual-gates) · [Checks](check_three_vector.py)

## One gate

Take the real root $t$ of $X^3-X^2-2X-1$. This polynomial has discriminant $-31$ and no rational root. Write $K=\mathbb Q(t)$, $\mathcal O=\mathbb Z[t]$, choose a nonreal embedding $\tau$ and put $\nu(a)=|\tau a|^2$.

For any $d\ge1$ use the lattice
$$
 V=\{x\in\mathcal O^{d+1}:\textstyle\sum_i x_i=0\}.
$$
It has integer rank $3d$ and its observed vectors lie in the usual complex hyperplane of dimension $d$ with its Euclidean norm. Use the basis $e_i-e_{d+1}$ over $\mathcal O$ if square integer matrices are wanted. Put $n=d+1$ and take these permutations of coordinates.

* For $n$ odd take $S=(1\ 2\ \cdots\ n)$ and $R=(1\ n)$.
* For $n$ even take $S=(1\ 2\ \cdots\ n-1)$ and $R=(1\ n)$. The cycle is the identity for $n=2$.

They generate $\Gamma=\mathfrak S_n$ by conjugating the transposition by the cycle. The orders are coprime. Use only the gate
$$
 \boxed{\displaystyle
    G(X,Y)=\left((1+t)S X+t R Y,\quad
                     t S X+(1+t)R Y,\quad t^2(S X+R Y)\right).
 }                                                               \tag{1}
$$
For several columns the permutations act on the left. Use [the list axioms](2026-12-26-all-paired.md#the-gate-and-the-criterion) of normalization, nonnegativity, permutations, zero padding, and preservation of outside probabilities and operated mass. All labels are actual lattice points. In particular the rules have no access to a history.

**Theorem 1.** The following hold for every $d$.

1. On vector labels there is exactly one global rule, assigning to each occurrence its squared norm at $\tau$ divided by the sum of these squared norms.
2. Even on the descendants of a single nonzero vector list this is the only rule. More generally take labels with $r\ge1$ columns in $V$ and fix any nonzero starting list $B$. Let $E\subseteq K^{1\times r}$ be the span of **all rows** of its matrices. Every rule on its descendants, throughout the entire experiment, is given by one positive semidefinite Hermitian form $h$ on the complex span of $\tau E$. The reading on $X$ is
$$
                         \sum_{i=1}^{d+1} h(\tau X_{i,*}).          \tag{2}
$$
The form is unique. The only normalization is that the sum of (2) on $B$ is one. Conversely every such form works.
3. In particular, start with the $r$ labels $(e_1-e_n)e_j^{\mathsf T}$ for $1\le j\le r$. The laws are exactly
$$
               \tfrac12\operatorname{Tr}\big(\rho\,(\tau X)^*\tau X\big),
               \qquad \rho\ge0,\quad \operatorname{Tr}\rho=1,        \tag{3}
$$
with $\rho$ complex Hermitian. The number of columns is unrestricted. This single gate gives both the vector law and tomography.

**Theorem 2.** On this lattice three is the minimum number of vector outputs of a two-input integer linear gate forcing the vector rule. This includes integer linear maps that are not assumed to respect the field. In fact even a menu of gates with at most two outputs each cannot do it. The same lower bound holds on the analogous hyperplane lattice over every mixed cubic order.

The assertion concerns this choice of vector lattices. The minimum for scalar gates over an arbitrary prescribed order is a [different problem](../minimum-output-gate/README.md).

## How to recover operations that were never supplied

Write $H$ for the scalar three-output gate in (1) with $S=R=I$. This is the [primitive slope construction](2026-12-26-three-orders.md#an-infinite-family-at-every-primitive-slope) for $u=v=L=1$. Its matrix $A$ satisfies $(\tau A)^*\tau A=I_2$. Indeed $\overline{\tau t}+\tau t=1-t$, $\nu(t)=1/t$ and $1-t+2/t+1/t^2=0$. All entries are nonzero. The last row contains two copies of a unit, so a reduction to a subpermutation is impossible. Thus the [scalar theorem](2026-12-26-three-test.md#classification-of-individual-gates) gives tomography for $H$ on the descendants of the coordinate rows in every size.

Call an operation extended if it applies $H$ or applies any $\gamma\in\Gamma$ to a single entry preserving that entry's probability. These include $G$ by composition. Every rule on the actual $G$ descendants of $B$ **extends** to a rule for all these operations, agreeing with the original everywhere on its domain. No invariance under permutations of vector coordinates has been assumed.

In a split against zero, the three multipliers in either slot form the same multiset
$$
                              C=(1+t,t,t^2).
$$
The common permutation is $S$ or $R$ depending on the slot. A uniform depth-$m$ split of $X$ can therefore give $(c_w\gamma X)_{|w|=m}$, where $c_w$ runs through all indexed products of $m$ elements of $C$, whenever $\gamma$ is a word of length $m$ in $S,R$. Every $\gamma$ is available for **every sufficiently large $m$**. Indeed any fixed word can be padded with identity words of the two coprime orders. This works for the identity too.

Write $L_m(Z)$ for the disjoint union of $c_w Z$ over these indexed words on an entire list $Z$. The following simulations use just $G$.

* One can reach $L_m(Z)$ from $Z$, with each old entry accounting for exactly the total mass of its copies, by using identity words. Choosing a different permutation word on one entry simulates the corresponding rotation of that entry with the same mass statement.
* To apply $H$ to $X,Y$, first split them using words for $S^{-1},R^{-1}$ respectively at a common depth $m$. Split all spectators by identity words. Pair the two outputs at each common index $w$ and apply (1). This gives precisely $L_m$ of the target list. Summed over the copies it preserves the operated total and each spectator reading.

Both simulations work inside every indexed copy of an earlier lift, by linearity. Thus every extended descendant $Z$ has $L_m(Z)$ actually reachable from $B$ for all sufficiently large $m$. On $Z$ define the probability of an entry by summing the readings of all its indexed copies in any such $L_m(Z)$. Two lifts can be taken to a common larger depth by identity words of sufficiently large lengths, preserving the sums. Identical labels in the common list have identical readings, so collisions between copies cause no ambiguity. This proves independence of $m$ and of the route to $Z$. The simulations verify the extended operation rules. Ordinary permutation and zero padding commute with these lifts. For an actually reachable $Z$ use an identity split from $Z$ itself to see equality with its original readings.

## Reading a label in any context reached from the same start

Use this extended rule throughout. For any reached list $Z$ of length $l$, restrict to $H$ operations from it. Run them first on the formal rows of $I_l$, mapping a coefficient row $a$ to $\sum a_j Z_j$. Pulling back the actual rule gives a law on formal arrays. The projection always has nonzero total squared norm by the scalar isometry and $Z\ne0$. Thus it is a valid list at every step, even when individual formal rows project to zero. By scalar tomography every such formal reading is a Hermitian form of the coefficient row at $\tau$. In particular a split of an entry multiplies its reading on each branch by $\nu(c)$ for the corresponding scalar $c$.

For this fixed start $B$ the probability of any reachable label $X$ is the same wherever it occurs. Indeed two complete $H$ splits of the starting list include two copies of $t^3B$ coming from the two orders of $t,t^2$. Run one procedure producing $X$ on one copy and another on the other. The two resulting occurrences of $t^3 X$ agree in probability. For each one, changing all other copies to the very same procedure as that copy leaves its reading unchanged by the spectator rule. Running the same procedure in every copy gives exactly the double split of its final list, since scalar multiplication commutes with all extended operations. The observed number is therefore $\nu(t)^3$ times the original reading. This proves the assertion.

Write $w_B(X)$ for this reading. In particular
$$
          w_B(t X)=\nu(t)w_B(X),\qquad
          w_B(\gamma X)=w_B(X)\quad(\gamma\in\Gamma).             \tag{4}
$$
This concerns one initial list. It entails no comparison between different initial experiments.

## Recovering one Hermitian form on the generated space

List the matrices $\gamma b$ for $\gamma\in\Gamma,b\in B$ as $Z_1,\ldots,Z_l$ with multiplicities. Let $\Phi$ send a row of coefficients to its combination of these matrices. In one extended experiment create $t^m Z_i$ simultaneously for all $i$ by repeating the double split with its two copies of $t^3$, then rotating as needed. Apply formal scalar tomography at this list, including its spectators. Restrict the resulting form to the chosen $l$ positions and divide by $\nu(t)^m$ to obtain a positive semidefinite Hermitian form $J$ on coefficient rows.

For every $v\in\mathbb Z_{\ge0}[t]^l$, the vector $t^{m+h}\Phi(v)$ is reachable for some $h\ge0$, with reading
$$
                      \nu(t)^{m+h}J(\tau v).                     \tag{5}
$$
Indeed obtain disjoint copies of each input with a common multiplier $t^{3j}$ by repeating the double split. Multiply individual copies by any further powers of $t$ using single splits. Add the terms in a complete binary tree, padded with zeros, using the third output $t^2(x+y)$ at each vertex. On formal coefficients the result is exactly $t^h v$, proving (5). Arbitrarily increasing $h$ is allowed by (4). This argument needs no subtraction gate.

If $v=v_+-v_-\in\mathcal O^l$ lies in $\ker\Phi$, write both parts with nonnegative coefficients in $t$. Apply (5) to $2v_+,v_++v_-,2v_-$ with a common final exponent. The three labels are identical. The parallelogram law for $J$ gives $J(\tau v)=0$. Positivity kills the corresponding cross terms. Clearing denominators and extending a $K$-basis of relations proves that $J$ descends to a Hermitian form $J_0$ on the complex span of $\tau Z_i$. Every extended reachable label is $\Phi(v)$ for some such nonnegative coefficient vector, by (1) and the group action. Hence (4) and (5) identify its reading with $J_0$.

This form is unique and invariant under $\Gamma$. In fact (5) determines the quadratic readings on every combination with nonnegative integral coefficients of the vectors $\tau Z_i$ and $(\tau t)\tau Z_i$. They span the full space over the reals since $\tau t$ is nonreal. Evaluating on these vectors and on their pairwise sums determines the real quadratic form, hence the Hermitian form. Rotating the reached labels preserves all these readings by (4). Also the extension by copying was determined by the actual list rule. This proves uniqueness for the original experiment.

The generated space consists of all row arrays in the complex span of $\tau E$ whose row sum is zero. For a generating matrix $X$, applying $1-(ij)$ gives $(e_i-e_j)(X_{i,*}-X_{j,*})$. Permutations move this row difference to any pair. The differences span the rows themselves, since the sum is zero. This proves the assertion.

Extend $J_0$ to arbitrary arrays of these rows by first subtracting their mean. Permutation invariance makes the diagonal Hermitian blocks all equal and the off-diagonal blocks all equal. On arrays of sum zero this reduces to (2), with the difference of those two blocks as $h$. It is positive semidefinite, as seen on two opposite rows, and unique by that same test. Conversely (2) respects each independent permutation and the scalar isometry, hence (1), with exactly the stated normalization. For one column this forces the squared norm rule, and for the indicated $r$ labels it gives (3). This proves Theorem 1. $\square$

## Why two outputs fail even for arbitrary integer matrices

Suppose a two-input gate has the vector Born law among its rules. It preserves the sum of the two squared norms. To see this, append a fixed nonzero spectator and use invariance of its probability. The resulting identity is an identity of real quadratic forms on the rational lattice tensored with $\mathbb R$.

In the basis $e_i-e_n$ let $J=I_d+\mathbf1\mathbf1^{\mathsf T}$ be the rational positive definite Gram matrix. The visible norm at $\tau$ has kernel exactly the entire real-place summand. Thus each output ignores that summand at the visible place. For clarity, complexify the rational map and use coordinates indexed by the three embeddings. The block from the real embedding into $\tau$ is zero. The Galois group of the normal closure is the full symmetric group on the three embeddings, since conjugation is a transposition and the action is transitive. It sends that block vanishing to every ordered pair of different embeddings. Therefore the map is $K$-linear, since in these coordinates scalar multiplication is diagonal. With fewer than two outputs it cannot be injective at $\tau$, so suppose it has two.

Write $J_2=\operatorname{diag}(J,J)$ and $T_e$ for the square matrix of the gate at embedding $e$. The isometry and its conjugates give
$$
                      T_e^{\mathsf T} J_2 T_f=J_2
                           \qquad(e\ne f).
$$
Each is invertible. Fixing $e$ proves the other two matrices equal, so all entries of the original gate are rational. They are integers since the map preserves the order lattice and $1\in\mathcal O$. Thus it acts on the ordinary integer root lattice $A_d\oplus A_d$ by an integral isometry, necessarily onto by determinants.

The shortest nonzero vectors are exactly the vectors $e_i-e_j$ in either summand. Joining two of them when their inner product is nonzero gives two connected components, one for each summand. Indeed roots sharing an index are adjacent, and two disjoint pairs have a third root meeting both. Each component spans its summand. Hence the gate permutes the two summands with individual isometries. It also preserves the list rule proportional to the fourth powers of the visible norms. That rule differs on $x,2x$ for any nonzero $x$ and works simultaneously for every such gate. This proves Theorem 2. $\square$

## Exactly how many applications identify the state from the final list?

**Theorem 3.** Start with the $r$ labels in (3), for any $d\ge1$. The least number of applications of (1) in a fixed experiment for which the probabilities on the **single final list** determine every density matrix is
$$
                     \boxed{\left\lceil\frac{3r(r-1)}4\right\rceil}.
$$

Set $M=\binom r2$. Call a use with just one nonzero input a split and a use with two nonzero inputs a mix. Write $s,m$ for their respective numbers. Zero gates contribute nothing. Every probability is a real linear functional of the Hermitian matrix. Their span must have dimension $r^2$, since it contains trace and a missing direction gives two indistinguishable perturbations of $I_r/r$. Initially the dimension is $r$. Each split adds no new reading to the historical span. Each mix adds at most two since the output total is known from the inputs. Hence $m\ge M$. A final list has at most $r+2s+m$ nonzero positions, so $2s+m\ge2M$. This gives $s+m\ge\lceil 3M/2\rceil$.

### Spending each extra copy

Orient the edges of the complete graph on the $r$ indices. A directed edge $i\to j$ means that a copy of root $i$ is used as a reference in the calculation for root $j$. Begin with a group of size $r\bmod4$ and follow it by groups of four. Direct all edges between groups forwards. Use an increasing order in the initial group. In each group of four put a directed triangle on the first three vertices and direct the remaining three edges toward the fourth.

All vertices have even outdegree except for at most one. Indeed a group of four has internal outdegrees $2,2,2,0$, and the smaller initial group contributes at most one odd outdegree. Thus
$$
                  \sum_i\lceil\deg^+(i)/2\rceil=\lceil M/2\rceil.
$$
Use exactly this many splits. Split each root $\lceil\deg^+(i)/2\rceil$ times on its descendants, always in the second input slot with the first zero. Each split adds two leaves and keeps every leaf a known nonzero multiple of $v e_i^{\mathsf T}$, since $v=e_1-e_n$ satisfies $Rv=-v$. Reserve one leaf as the active entry at $i$ and one for each outgoing edge. Keep any spare as a spectator.

At vertex $j$ successively mix its active entry in the second slot with each incoming reference in the first. Take earlier groups first, with internal edges last. Retain the second output as the next active entry. Leave the first and third outputs undisturbed. This takes exactly $M$ mixes. The column at $j$ in the active entry remains a known nonzero multiple of $v$, as all references have other indices.

### Reading the final list

First add the final readings belonging to each vertex's calculation, including its last active entry. The sum is the initial active reading plus all its incoming reference readings. Each of those is a known positive multiple of its own root's diagonal probability. Process groups in order. In the initial group this is triangular. Within a group of four, after subtracting contributions from earlier groups, the three cycle equations each involve their own unknown diagonal and the preceding diagonal with positive coefficients. The determinant is the **sum** of the two positive products, since the cycle has odd length. Solve them, then the fourth diagonal. This determines all diagonals including in cases where some are zero. Reversing each calculation from its terminal active entry now recovers every intermediate active reading by subtracting the known reference at each step from the output sum.

Define the sesquilinear pairing
$$
         [X,Y]=\tfrac12\operatorname{Tr}(\rho\,(\tau X)^*\tau Y).
$$
At any mix with reference $X$ and active entry $Y$, the three output readings and the known input readings recover the complex number $[SX,RY]$. The third output gives its real part. After removing the diagonal terms the first gives twice the real part of its product by $\overline{(1+\tau t)}\,\tau t$, a nonreal number.

Process the groups forward again. To recover an edge $i\to j$, $X$ has only column $i$, while $Y$ has column $j$ and contributions from earlier references to $j$. The desired off-diagonal entry occurs with nonzero coefficient, since
$$
              (Sv)^{\mathsf T} Rv \ne 0.
$$
Indeed for odd $n$ the two roots share one index, for even $n>2$ they also share one, and for $n=2$ they are opposite. All other terms use pairings of $i$ with the earlier references. On edges from previous groups these are already known. First do **all** such edges into the current group. Then do the three cycle edges, each the only internal reference to its target, and finally those into the fourth vertex. Their mutual reference pairings have just been recovered on the triangle. In the initial group use increasing target index. Hence every off-diagonal entry is determined. No historical observations were needed. $\square$

[Exact tests](check_three_vector.py) construct the ending lists and check the rank of their actual Hermitian readings by reduction at a split prime. The rank calculation checks the experiment separately from the reconstruction argument.
