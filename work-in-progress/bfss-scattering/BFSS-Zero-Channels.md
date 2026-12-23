# Which finite BFSS rotation sectors have continuum down to zero?

The [cluster formula](BFSS-Cluster-Thresholds.md#theorem-1-rotation-resolved-essential-spectrum) has an explicit zero-energy specialization. It distinguishes three, four and at least five colors. We also bound the energy price of large rotation weights and give sequences of *finite positive* continuum thresholds tending to infinity.

Use the same relative undeformed $H_N$ and physical $\operatorname{Spin}(9)$ weights $\lambda_1\ge\lambda_2\ge\lambda_3\ge\lambda_4\ge0$, all integral or all half-integral. Write $\nu_{N,\lambda}$ for the bottom of the essential spectrum in that type, with $+\infty$ for an empty essential spectrum.

## Theorem 1. Threshold table

The essential spectrum is the full half-line $[0,\infty)$ precisely under the following conditions.

| Matrix size | Condition |
|---|---|
| $N=2$ | The [exchange-sensitive finite angular test](BFSS-Open-Channels.md#6-finite-representation-rule) gives a nonzero channel |
| $N=3$ | $\lambda_3+\lambda_4\le4$ |
| $N=4$ | $\lambda_4\le6$ |
| $N\ge5$ | Every rotation type |

For each fixed $N$, the direct sum of all excluded types has a strictly positive spectral lower bound when nonempty. This is a bound on the **whole** Hamiltonian in that sum. It does not exclude positive point spectrum in types where the continuum reaches zero, as the [SU(2) singlets](BFSS-Embedded-Singlets.md#corollary-2-positive-singlet-eigenstates) illustrate.

## Theorem 2. Large rotation weights

For $2\le N\le4$ there are $c_N>0,C_N<\infty$ with
$$
H_N|_\lambda\ \ge\ c_N\lambda_N^{4/3}-C_N .
\tag{1}
$$
For $N=3,4$ there are explicit fixed dominant shifts $\tau_N$ and types
$$
\lambda(j)=2j(\epsilon_1+\cdots+\epsilon_N)+\tau_N,\qquad j=1,2,\ldots,
$$
whose continuum thresholds obey
$$
c\,j^{4/3}\le\nu_{N,\lambda(j)}\le C\,j^{4/3}
\quad\text{for all large }j .
\tag{2}
$$
Thus a sector can have a long interval below breakup even though the unrestricted continuum starts at zero. The bound does not guarantee an eigenvalue below its own threshold.

## 1. Completely separated centers

Use the all-singleton channel of the [cluster theorem](BFSS-Cluster-Thresholds.md#1-operator-and-channels). Its relative center space consists of $N-1$ spatial vectors under an orthonormal choice of Jacobi coordinates. Its center spin module is $\mathcal S^{\otimes (N-1)}$ as a rotation representation, where $\mathcal S$ is the [single-color 256](BFSS-Open-Channels.md#6-finite-representation-rule). Let $\mathcal A_N$ denote the set of rotation types occurring in this channel, with exchange imposed. Each of them has $\nu_{N,\lambda}=0$ since the internal sum is zero.

For $N\ge3$ the [generic permutation argument](BFSS-Cluster-Thresholds.md#6-reducing-the-threshold-to-normalizable-subclusters) shows that forgetting exchange leaves exactly the same set of rotation types. In the ordered space almost every configuration has vectors of maximal possible rank. For $k=N-1\le8$ their common stabilizer is the inverse image in $\operatorname{Spin}(9)$ of $SO(9-k)$ acting on the unused directions. Thus occurrence is equivalent to the restriction of $V_\lambda$ sharing a constituent with $\mathcal S^{\otimes k}$ on that stabilizer. Indeed on each regular orbit the assertion is the matrix coefficient decomposition for functions with values in the spin fiber. Gram matrices parametrize the shapes locally and the regular orbits have the same stabilizer up to conjugacy. A nonzero occurrence gives an $L^2$ test by multiplication by a compactly supported shape function. For $k\ge9$ the generic stabilizer is just the central double cover of the identity.

Here are the branching details. We use the orthogonal highest-weight interlacing rule as in [OpenAI, *Positive eigenvalues of the relative SU(2) BFSS Hamiltonian*, Lemma 3.1](https://github.com/openai/math/blob/main/preprints/Positive-eigenvalues-of-the-relative-SU-2-BFSS-Hamiltonian-October-5-2026/positive-eigenvalues-relative-su2-bfss.pdf) and its orthogonal branching reference. At a step from $B_l$ to $D_l$ one has
$$
\alpha_1\ge\beta_1\ge\alpha_2\ge\cdots\ge\alpha_l\ge|\beta_l|,
$$
and from $D_l$ to $B_{l-1}$ one has
$$
\beta_1\ge\gamma_1\ge\beta_2\ge\cdots\ge\gamma_{l-1}\ge|\beta_l|,
$$
with the same weight lattice parity. Put $b=0$ in the integral case and $b=1/2$ otherwise. Taking the smallest nonnegative choices gives successively
$$
(\lambda_2,\lambda_3,\lambda_4,b),\quad
(\lambda_3,\lambda_4,b),\quad
(\lambda_4,b,b),\quad (b,b).
\tag{3}
$$

**Three colors.** Every $\operatorname{Spin}(7)$ constituent of $V_\lambda$ has first two coordinates at least $\lambda_3,\lambda_4$ respectively. Every weight of the slow module has sum of its two largest absolute coordinates at most 2 by its three highest weights. The tensor square therefore requires $\lambda_3+\lambda_4\le4$. For sufficiency the restriction of $\mathcal S$ contains
$$
(0,0,0),\ (1,0,0),\ (2,0,0),\ (1,1,0),\
(1/2,1/2,1/2),\ (3/2,1/2,1/2)
$$
by interlacing. Every $(\lambda_3,\lambda_4,b)$ satisfying the condition is a sum of two entries in this list. For integral second entry 0, 1 or 2 use respectively zero, one or two copies of $(1,1,0)$ and the available single rows. For half-integral second entry $1/2$ use a spin entry and a single row, and for $3/2$ a spin entry and $(1,1,0)$. Tensoring highest vectors realizes every such sum.

**Four colors.** The first coordinate after three steps is at least $\lambda_4$ and every slow factor contributes at most 2. On $\operatorname{Spin}(6)$ the list contains $(a,0,0)$ for $a=0,1,2$ and $(a,1/2,1/2)$ for $a=1/2,3/2$. Triple sums give $(\lambda_4,b,b)$ for every allowed $\lambda_4\le6$.

**At least five colors.** After four steps the stabilizer is $\operatorname{Spin}(5)$ or a subgroup of it. The two minimal possibilities in (3) are the trivial and spin representations. Each already occurs in $\mathcal S$ restricted to $\operatorname{Spin}(5)$, and one may fill all the other tensor factors with trivial representations there. Restrict further as necessary. This proves the table for $\mathcal A_N$.

## 2. Why other clusters cannot lower the table's zero boundary

For $N=2$ use the [simultaneous compactness of the absent sector](BFSS-Open-Channels.md#4-confinement-and-a-closed-complement) and the unique singlet kernel from [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), Theorem 1.1. We inductively prove a positive gap on the sum outside $\mathcal A_N$, with the empty case vacuous.

Suppose $N\ge3$. In any proper cluster channel forget exchange temporarily and decompose the internal factors into rotation types. If all internal labels lie in their own $\mathcal A_{n_j}$ (size one contributes a trivial factor), every total type is in $\mathcal A_N$. In fact replace one copy of each internal type by its realization on fully separated centers. Together with the original relative centers this embeds the representation into the ordered all-singleton channel by the orthogonal Jacobi decomposition and Clifford tensor product. For $N\ge3$ ordering does not change the available total types. This argument uses occurrence only and imposes no multiplicity comparison.

Thus on the sum of total types outside $\mathcal A_N$, at least one internal factor must be in its excluded sum. By induction, the cluster energy there is at least the minimum of the nonvacuous smaller gaps. Restoring exchange cannot lower it. If no such factor is available, the corresponding channel space is empty. The [uniform exterior lower bound](BFSS-Cluster-Thresholds.md#4-the-exterior-lower-bound) therefore puts the essential spectrum of the *joint* excluded sum strictly above zero. The unique zero state is a singlet, present as a type in $\mathcal A_N$ by Section 1. An accumulation of positive eigenvalues at zero on the excluded sum would put zero in its essential spectrum. This proves the positive spectral gap and Theorem 1. $\square$

## 3. A rotation cost before fermionic cancellation

We give the estimates for (1) since a large first weight alone would give no such result. With $X=(X_i)_{i=1}^9$ and $V_N$ the bosonic potential, there are commuting traceless Hermitian matrices $C_i$ satisfying
$$
\left(\sum_i |X_i-C_i|^2\right)^{1/2}\le C_N V_N(X)^{1/4}
\tag{4}
$$
in the trace norm convention $|A|^2=\operatorname{Tr}(A^*A)$. Here is an elementary finite-size proof. If all commutators vanish the claim holds. Otherwise rescale so their maximum norm is one. Diagonalize the first matrix and group consecutive eigenvalues at every gap larger than one, so each group has diameter at most $N$. Replace the matrix on each group by its mean. All off-group entries of every other matrix are bounded in squared sum by the corresponding commutator square with the first. Compress the other matrices to these blocks. Their mutual commutators differ from the compressions of the original ones only by products of the discarded off-block parts, bounded in this normalization. Apply the argument recursively to the remaining list in each block, rescaling by the square root of its own maximum commutator norm if nonzero. The number of steps and all dimensions are bounded, and replacing by block means preserves trace. This gives a bounded change, hence (4) by scaling.

The spatial span of the commuting tuple has dimension at most $N-1$ by diagonalization and the trace constraint. Consider the subgroup fixing an $(N-1)$-plane containing that span and rotating its orthogonal complement. For every unit infinitesimal generator $T$ there, $|TX|\le C_N V_N^{1/4}$. In type $\lambda$, the Casimir of this subgroup is at least $c_N\lambda_N^2$ by interlacing. Consequently, for large $\lambda_N$,
$$
\tfrac12\|\nabla\Psi\|^2+\int V_N|\Psi|^2
\ge c_N \lambda_N^{4/3}\|\Psi\|^2 .
\tag{5}
$$

For clarity about the subgroup depending on the point, take one isometric copy of $V_\lambda$ with smooth compact basis vectors $\Psi_j$ and evaluate the copy at $X$ by a linear map $M_X:V_\lambda\to\mathcal F_N$. At this point, summing over an orthonormal Lie algebra basis of the chosen subgroup gives
$$
c_N\lambda_N^2\|M_X\|_{\rm HS}^2
\le\sum_T\|M_X\,d\lambda(T)\|_{\rm HS}^2
\le C_N\|M_X\|_{\rm HS}^2+C_N V_N^{1/2}\sum_j|\nabla\Psi_j(X)|^2 .
$$
Indeed the total infinitesimal action consists of a bounded spin matrix and the derivative in direction $TX$. No derivative of the chosen subgroup is taken. Absorb the spin term and combine with the potential by minimizing $c\lambda_N^2/y^{1/2}+y$ for $y>0$. The commuting set has measure zero. Integrate and divide by the copy dimension. To see that this gives (5) for any test in the isotypic space, the bosonic form is rotation invariant and hence a matrix on the multiplicity space tensored with identity on $V_\lambda$. One can apply the preceding argument to every copy generated by a multiplicity vector in the finite rotation span of the test. This span is finite since the isotypic vector has only finitely many coefficients in a basis of $V_\lambda$; the rotated components remain smooth and compact. This proves (5) on the core. The actual fermion term is bounded below by $-C_N |X|$. We next treat large $|X|$ where this error could exceed (5).

## 4. The large-radius induction

A tensor observation keeps track of the high weight through cluster splitting. In a proper channel of $H_N$ with $N\le4$, let the internal rotation types be $\mu^{(j)}$. Set $l_j=\mu^{(j)}_{n_j}$ when $n_j\ge2$ and $l_j=0$ otherwise. Any total type there satisfies
$$
\lambda_N\le 2(k-1)+\sum_j l_j .
\tag{6}
$$
For a nonsingleton internal factor write its weight as the sum of the integral partition with rows $\mu_i^{(j)}-l_j$ for $i<n_j$, zero thereafter, and a dominant weight of first coordinate $l_j$. It occurs in the tensor product of those representations by the highest-vector construction. The integral partition is realized in functions of $n_j-1$ spatial vectors. Indeed use powers of the successive highest minors, formed by pairing the first $i$ vectors against an isotropic highest flag of length $i$, with exponents the successive row differences, and multiply by an invariant Gaussian. These polynomials are nonzero, and the positive-root operators kill the minors by alternation. Together with the $k-1$ relative center vectors there are now $\sum(n_j-1)+k-1=N-1$ vector arguments. The remaining factors have all absolute weight coordinates at most $2(k-1)+\sum l_j$. Evaluating on generic vector configurations as in Section 1 and using the subgroup Casimir labels, the first coordinate of a shared stabilizer type is at least $\lambda_N$ and at most this bound. This proves (6) even before imposing exchange.

We prove (1) by induction. For $N=2$ it follows also from [OpenAI, Proposition 3.4](https://github.com/openai/math/blob/main/preprints/Positive-eigenvalues-of-the-relative-SU-2-BFSS-Hamiltonian-October-5-2026/positive-eigenvalues-relative-su2-bfss.pdf): take its integer cutoff proportional to $\lambda_2$ for large $\lambda_2$, obtaining a form lower bound by $c\|\nabla\Psi\|^2+c\lambda_2\int|X||\Psi|^2$. The full rotation Casimir as in the argument of (5), now with $|TX|\le C|X|$, gives the centrifugal term $c\lambda_2^2/|X|^2$. Minimizing gives (1).

Suppose (1) holds at smaller sizes. By (6) all proper channels in type $\lambda$ have form lower bound $c L^{4/3}$ for large $L=\lambda_N$, with uniform $c>0$ at fixed size. Suppose for contradiction there are unit compact core tests of such types with $L\to\infty$ and physical energy $o(L^{4/3})$. Localize radially in squares to the unit ball enlarged by a fixed factor and dyadic annuli $R\le |X|\le C R$, with total error $O(1)$ and no change of type. Select a normalized piece with the same small-energy property. By (5) and the fermionic linear bound, it must be on an annulus with $R\ge c_0 L^{4/3}$. In particular its energy is $o(R)$.

Use the [finite invariant angular covering](BFSS-Cluster-Thresholds.md#4-the-exterior-lower-bound) with tolerance $\tau=1/4$. An angular piece of energy $o(L^{4/3})$ is again available, and the region separated from commuting matrices is impossible by quartic growth. On a tube the [two-projection estimates](BFSS-Cluster-Thresholds.md#3-the-two-fast-projections) still hold here. We specify the uniformity: the raw derivative and multiplier bounds (5) of the cluster paper require only energy $O(R)$, concentration (9) requires the charge norm divided by $\sqrt R$ to go to zero, and the projected error $O(1/R)$ in (10) uses only the raw bounds. These conditions follow from energy $o(R)$. Neither the constants nor the rotation-invariant cutoffs depend on the type.

Thus the projected slow amplitude has norm at least $1-\tau-o(1)$ in the given type, and slow charge norm at most $o(L^{2/3})+O(1/R)$. This contradicts the channel lower bound from (6). This proves (1) by induction. In particular the proof rules out a lowering of the exponent by correlations between rotation and the fast fermions at large radius.

## 5. Explicit channels attaining the exponent

Use the partition consisting of one pair and $N-2$ singletons for $N=3,4$. Its internal variables are three real nine-vectors $X^1,X^2,X^3$ of the relative pair. There are $N-2$ Jacobi center vectors $z_1,\ldots,z_{N-2}$. Put $w_i=e_{2i-1}+i e_{2i}$ in the complexified spatial representation, choosing the positive-root convention for the isotropic highest flag. For $a<b$ let $\Delta_{ab}$ be the determinant of the pairings of $w_1,\ldots,w_N$ with the $N$ columns
$$
X^a,\ X^b,\ z_1,\ldots,z_{N-2}.
$$
Then $P=\sum_{a<b}\Delta_{ab}^2$ is a gauge-invariant polynomial, since the three minors transform by the orthogonal exterior square of color. It is nonzero by taking just two active rows and the center columns along independent odd coordinate axes. Each determinant is highest of weight $\epsilon_1+\cdots+\epsilon_N$, by the exterior flag, so $P^j$ is highest of weight twice $j$ times this sum. Using orthonormal Jacobi coordinates, an exchange of singletons multiplies the determinant by a sign that disappears on squaring.

Fix a highest vector in the tensor of gauge-invariant pair spinors and the exchange-invariant center spinors, of weight $\tau_N$. Such a space is nonzero: both exterior empty vectors are fixed by the indicated gauge and label transformations in the polarization of the threshold paper, and the fixed space is rotation stable. For specificity one may choose the lexicographically largest highest weight in that finite space.

In the angular space (11) of the cluster paper take the product of this spin vector, $P(X/|X|,z)^j$ with $|z|=1$, and a fixed nonzero smooth bump of $|X|/j^{1/3}$ supported in $(1,2)$. Normalize. It has type $\lambda(j)$, and is a legitimate internal form test. Its angular kinetic cost in $X$ is at most $C j^2$ before the radius factor, since a polynomial restricted to the unit sphere of degree $4j$ uses only harmonics through degree $4j$. The radial derivative costs $O(j^{-2/3})$ in squared norm. The kinetic, quartic and linear terms after including the radius are therefore bounded above by $C j^{4/3}$ in total. There is no center kinetic cost in the angular threshold infimum. This proves the upper half of (2); the lower half follows from (1). $\square$

[Checks](checks/check_bfss_zero_channels.py) enumerate the small-rank branching conditions and test the highest minors and the Jacobi exchange sign. These results classify the zero boundary of the essential spectrum. They do not assert positive bound states at every matrix size.
