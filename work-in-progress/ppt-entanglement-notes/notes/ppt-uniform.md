# A uniform entanglement-breaking length for PPT maps in each fixed dimension

Research manuscript, December 13, 2026.

**Theorem A.** For every $d$ there is a finite $N(d)$ such that the composition of **any** $N(d)$ PPT maps, with all matrix sizes at most $d$, is entanglement breaking.

Positive trace normalization, a common invariant state, and repetition of a single map are all unnecessary. Together with [the arbitrary-length construction](ppt-arbitrary.md) this gives a finite but unbounded hierarchy of worst-case lengths as the dimension grows. The proof of the upper bound here is independent of that construction.

We use PPT in the sense that both $T$ and $T\circ\mathsf t$ are completely positive, where $\mathsf t$ denotes matrix transpose. This is equivalent to the output-transpose convention, by conjugating Kraus matrices. We call a CP map entanglement breaking (EB) if it admits a family of Kraus matrices of rank at most one. Equivalently its Choi matrix is separable, since a Kraus family gives a rank-one decomposition of the Choi matrix into projectors on the vectors of matrix entries. The Schmidt number of the map is the minimum, over Kraus families, of the maximum rank. These definitions apply to unnormalized maps.

The point of departure is the dimension-drop strategy of Christandl, Müller-Hermes and Wolf in [*When Do Composed Maps Become Entanglement Breaking?*](https://arxiv.org/abs/1807.01266). Their conjecture that every PPT map on $M_d$ has Schmidt number at most $d-1$ for $d\ge2$ would give a dimension bound directly. The case $d=4$ is treated in [Lee, December 2026](https://arxiv.org/abs/2612.11228). The individual eventual EB property is proved in [*Every PPT channel has finite entanglement-breaking index*](https://arxiv.org/abs/2608.13551). We prove a uniform bound allowing arbitrary changes of map by showing that hypothetical maximal Schmidt number forces a different mechanism, uniform projective contraction up to changes of coordinates.

Our principal intermediate results are as follows.

1. For a PPT map, a Kraus space consisting of nilpotent matrices is jointly nilpotent. A Kraus space consisting of singular matrices must shrink some subspace. The two arguments exploit positivity after exchanging the two input legs in a tensor contraction.
2. The directions invisible to the determinant on a nonsingular PPT Kraus space are invisible to **all** mixed traces after normalizing an invertible element to the identity. In particular a determinant in at most two essential variables cannot occur in dimension $d\ge3$.
3. The doubly stochastic PPT maps of maximal Schmidt number have closure disjoint from maps with a product in their Choi kernel. This is a strict uniform positivity theorem.

## 1. Input transpose and the first nonzero trace

Write $T(X)=\sum_{a=1}^r A_a X A_a^*$ on $M_d(\mathbb C)$, and $\mathcal M=\operatorname{span}\{A_a\}$. In a fixed orthonormal basis use $A_a[y,x]$ for a matrix entry, output first. If $T$ is PPT there are matrices $B_b$ representing $T\circ\mathsf t$ with
$$
 \sum_a A_a[y,x]\overline{A_a[y',x']}
   =\sum_b B_b[y,x']\overline{B_b[y',x]}.                  \tag{1}
$$
Conjugating those $B_b$ gives Kraus matrices for $\mathsf t\circ T$. Pre- and post-composition by any CP maps preserve PPT. In particular arbitrary invertible left and right changes of the Kraus matrices are allowed.

Write $\operatorname{Tr}_{\rm op}$ for trace on the space of linear operators on $M_d$. The trace of a CP map is the sum of the squared absolute traces of its Kraus matrices, by expanding in matrix units. In particular,
$$
      \operatorname{Tr}_{\rm op} T^k
          =\sum_{a_1,\ldots,a_k}
                   |\operatorname{tr}(A_{a_k}\cdots A_{a_1})|^2 .
                                                                  \tag{2}
$$

**Lemma 1 (first trace).** If $k$ is the least positive integer with a nonzero trace of a word of length $k$ in the $A_a$, then the polynomial
$$
                     \operatorname{tr}\big(\sum_a z_a A_a\big)^k
$$
is nonzero. More precisely, the tensors of word traces on $k$ labelled positions for two different directed cyclic orders are orthogonal in the Hilbert space of their coefficients.

**Proof.** Fix the first order $1\to2\to\cdots\to k\to1$. Its tensor entries are $\operatorname{tr}(A_{a_k}\cdots A_{a_1})$. For $k=1,2$ there is just one directed cyclic order. Otherwise choose any second order distinct from the first. Some edge of the second order is not an edge of the first. By cyclic renumbering it is $j\to1$ with $2\le j<k$.

In the inner product of the first tensor with the second, conjugate the second. Put $C=A_{a_{j-1}}\cdots A_{a_2}$, interpreted as $I$ for $j=2$. The segment $1\to\cdots\to j$ of the first contraction and the edge $j\to1$ of the second yield the local factor
$$
        \sum_{a,b}(A_b C A_a)[y,x]\,
                         \overline{(A_a A_b)[y',x']},
$$
where $a,b$ are the labels at $1,j$. All other labels and the four indicated indices can be held fixed. Apply (1) at these two positions. The factor becomes
$$
     \sum_{\alpha,\beta} B_\beta[y,x']\,
           \overline{B_\alpha[y',x]}\,
                  \operatorname{tr}(\overline{B_\beta} C B_\alpha).
                                                                  \tag{3}
$$
For example the contracted indices in the trace give
$\sum_{u,v,t}\overline{B_\beta[t,u]} C[u,v] B_\alpha[v,t]$.

The sum of squared moduli of the traces in (3) over $\alpha,\beta$ and all the interior word labels is
$$
 \operatorname{Tr}_{\rm op}
    ((\mathsf t\circ T)\circ T^{j-2}\circ(T\circ\mathsf t))
      =\operatorname{Tr}_{\rm op} T^j=0
$$
by (2) and minimality of $k$. Every trace in (3) is zero. This proves the orthogonality, since the remaining tensor contraction can be arbitrary. All tensors within a directed cyclic order coincide by cyclicity. The symmetrized tensor is therefore nonzero, and its evaluation on the diagonal is the asserted nonzero polynomial by polarization. $\square$

**Corollary 2.** If every matrix in $\mathcal M$ is nilpotent then $T$ has spectral radius zero and all sufficiently long products of matrices in $\mathcal M$ vanish.

**Proof.** Lemma 1 precludes any nonzero word trace. All power traces of $T$ vanish by (2), so $T$ is nilpotent by Newton's identities. The Kraus matrices of a zero map all vanish, giving the last assertion by multilinearity. $\square$

We need a uniform version of the spectral assertion.

**Lemma 3.** For fixed $d,r$ consider any family of PPT Kraus tuples $(A_1,\ldots,A_r)$ such that for each fixed $z\in\mathbb C^r$ the eigenvalues of $\sum z_a A_a$ are bounded over the family. Then the associated CP maps have bounded spectral radius. Consequently each fixed mixed word trace is bounded over the family.

**Proof.** Suppose a sequence has spectral radii $R\to\infty$. For each member take
$$
               H=\sum_{n\ge0}(2R)^{-n} T^n(I).
$$
The series converges, $H\ge I$, and $T(H)\le2R H$. The new matrices $R^{-1/2}H^{-1/2}A_aH^{1/2}$ are bounded since the sum of their products with their adjoints is at most $2I$. Their CP map is PPT and has spectral radius one by similarity and scaling. Pass to a convergent subsequence of tuples. The limiting PPT map has radius one, but every linear combination of its Kraus matrices is nilpotent by the assumed bounds and the factor $R^{-1/2}$. This contradicts Corollary 2. Finally (2) bounds the squared absolute value of each word trace of length $k$ by $d^2$ times the $k$th power of the spectral radius. $\square$


## 2. Determinants and invisible directions

Suppose the Kraus space contains an invertible element. By an invertible change on the output we may assume $I\in\mathcal M$. Let $\mathcal A$ be the unital matrix algebra generated by $\mathcal M$. Put
$$
 \mathcal R=\{Y\in\mathcal A:\operatorname{tr}(YZ)=0
                                  \ \text{for all } Z\in\mathcal A\}.
$$
This is a two-sided ideal by cyclicity, and every member is nilpotent by its power traces.

**Theorem B.** The linear space of directions $Y\in\mathcal M$ with
$$
         \det(X+tY)=\det X
                \qquad(X\in\mathcal M,\ t\in\mathbb C)              \tag{4}
$$
is exactly $\mathcal M\cap\mathcal R$.

**Proof.** If $Y\in\mathcal R$ then every power trace of $X+tY$ is unchanged by the ideal condition, proving (4). Conversely suppose (4). Then $Y$ is nilpotent by setting $X=I$, so $L_t=(I+tY)^{-1}$ is polynomial in $t$. For every fixed $X\in\mathcal M$ one has
$$
      \det(zI-L_t X)=\det(zI+ztY-X)=\det(zI-X)
$$
by (4). The tuples $(L_t A_a)_a$ are PPT by output filtering. Apply Lemma 3 to conclude that all their mixed word traces are bounded in $t$, hence constant polynomials.

In particular for $Z=X_1\cdots X_k$ with $X_i\in\mathcal M$, put $Z_t=L_tX_1\cdots L_tX_k$. Both $\operatorname{tr} Z_t$ and $\operatorname{tr}(L_t Z_t)$ are constant, using $I\in\mathcal M$ for the extra first letter. The derivative of their difference at zero gives $\operatorname{tr}(YZ)=0$. This holds also for the empty word. Thus $Y\in\mathcal R$. $\square$

**Corollary 4.** For $d\ge3$, the nonzero polynomial $p(z)=\det(\sum z_a A_a)$ of a PPT tuple cannot depend on just two linear forms in $z$.

**Proof.** Normalizing the Kraus space to contain $I$ changes $p$ by a nonzero scalar. If the asserted dependence held, the common kernel of those two forms would yield directions satisfying (4), and hence the image of $\mathcal M$ in $\mathcal A/\mathcal R$ would have dimension at most two. This image contains the identity, so the algebra it generates is commutative.

It follows that the matrices in $\mathcal A$ are simultaneously upper triangular in some basis. Here is the argument. Take a composition series of invariant subspaces on $\mathbb C^d$, obtained by successive choices of minimal nonzero invariant subspaces in the quotients. On any irreducible factor $\mathcal R$ acts by zero. Indeed if $Yv\ne0$ there for $Y\in\mathcal R$, then $\mathcal A(Yv)$ is the entire factor, giving some $Z\in\mathcal A$ with $ZYv=v$. This contradicts nilpotence of $ZY\in\mathcal R$. The induced algebra is therefore commutative, so every irreducible factor is one-dimensional by the common eigenvector property over $\mathbb C$. This proves triangularity.

Conjugate the tuple into that basis, still preserving PPT. Write $a_{yx}=(A_i[y,x])_{i=1}^r$. By (1), whenever $a_{yx}=0$ all vectors $a_{yx'}$ are orthogonal to all $a_{y'x}$. Indeed the same entry of every $B_b$ vanishes by the diagonal instance of (1), and one applies (1) with the input indices exchanged. Triangularity thus makes the $d$ vectors $a_{ii}$ pairwise orthogonal, and all are nonzero since the space contains $I$. The determinant is the product of the resulting $d$ independent diagonal linear forms. Its invariant directions are exactly their common kernel, of codimension $d$ (use the diagonal forms as the first $d$ coordinates). This contradicts dependence on at most two forms. $\square$

## 3. Singular Kraus spaces shrink a subspace

For a subspace $U$ of inputs, $\mathcal M U$ denotes the span of its images under all members of the Kraus space. A shrunk subspace has $\dim\mathcal M U<\dim U$. The following is an Edmonds–Rado property for PPT Kraus spaces.

**Lemma 5.** If every member of the square PPT Kraus space $\mathcal M$ is singular then there is a shrunk subspace.

**Proof.** Select $A\in\mathcal M$ of maximal rank $s<d$. The zero case is immediate. Independent invertible input and output changes put $A$ in the form $\operatorname{diag}(I_s,0)$, with no effect on PPT or the existence of a shrunk subspace. For each $B\in\mathcal M$ write
$$
                B=\begin{pmatrix}X_B&Y_B\\ Z_B&D_B\end{pmatrix}.
$$
The Schur complement of $I_s+tX_B$ in $A+tB$ vanishes for all small $t$ by maximality. Its expansion gives
$$
           D_B=0,\qquad Z_B X_B^k Y_B=0 \quad(k\ge0).               \tag{5}
$$

Inside the common first $s$ coordinates define $V_0=0$ and
$$
    V_{j+1}=\operatorname{span}_{B\in\mathcal M}
                   (\operatorname{ran}Y_B+X_B V_j).
$$
These form an increasing sequence. We claim $Z_B V_j=0$ for every $B,j$. If so, letting $V$ be the stabilized space, the input space $V\oplus\mathbb C^{d-s}$ is mapped into $V\oplus0$, proving the lemma.

If the claim fails, let $j\ge1$ be the first failure. There is a nonzero product
$$
             Z_{B_j} X_{B_{j-1}}\cdots X_{B_1} Y_{B_0}             \tag{6}
$$
with the matrices independently chosen from $\mathcal M$. Indeed shorter products vanish by minimality. Put $H_i=V_i\ominus V_{i-1}$ for $1\le i\le j$ and use $H_0$ and $H_{j+1}$ for the last $d-s$ input and output coordinates respectively. In (6) only the successive blocks $H_i\to H_{i+1}$ matter. After the first $i$ steps the vector lies in $V_i$, and its component in $V_{i-1}$ cannot reach the final output in the remaining steps. Choose orthonormal coordinates adapted to the $H_i$ using the same change on both first $s$ spaces.

For each $0\le i\le j$ let $E_i\subseteq\mathbb C^r$ be spanned by the vectors of **conjugated** Kraus entries in the block $H_i\to H_{i+1}$. The corresponding block of $\sum z_a A_a$ depends only on the orthogonal projection of $z$ to $E_i$. For $i<i'$ the block $H_i\to H_{i'+1}$ is zero by the definition of $V_i$ and the first failure at $j$. Thus (1), as in Corollary 4, implies $E_i\perp E_{i'}$. We can now realize all the blocks in (6) with a **single** $B$, by adding the projections to $E_i$ of the respective coefficient vectors of $B_i$. This contradicts (5), proving the claim. $\square$

In particular the determinant polynomial of a doubly stochastic PPT tuple is nonzero. Indeed for an input projection $P_U$, unitality gives $0\le T(P_U)\le I$ and trace preservation gives $\operatorname{tr}T(P_U)=\dim U$. As its range is $\mathcal M U$, shrinking is impossible.


## 4. A uniform gap from product kernels

A positive map is strictly positivity improving if $T(xx^*)$ is positive definite for every $x\ne0$. Failure of this property is equivalent to the existence of nonzero $x,y$ with $y^*A_a x=0$ for all $a$, i.e. $\bar x\otimes y$ in the Choi kernel. In that case the coefficient spaces
$$
          U=\{z:(\sum z_a A_a)x=0\},\qquad
          V=\{z:y^*(\sum z_a A_a)=0\}
$$
satisfy $U^\perp\subseteq V$ by (1), choosing orthonormal bases containing the directions of $x,y$. Using an orthonormal coefficient basis adapted to $U\oplus U^\perp$ gives Kraus matrices all singular. Thus maximal Schmidt number forces strict positivity improvement.

**Theorem C.** For fixed $d\ge3$ there is $\eta_d>0$ such that every doubly stochastic PPT map of Schmidt number $d$ satisfies
$$
                       T(X)\ge\eta_d\operatorname{tr}(X)I
                       \qquad (X\ge0).                              \tag{7}
$$

**Proof.** Otherwise compactness gives a sequence of these maps with a doubly stochastic PPT limit having a product kernel. Indeed the Choi matrices are positive of trace $d$ and the minimum over unit $x,y$ of $y^*T(xx^*)y$ is continuous. Choose convergent Kraus tuples of length $r=d^2$ by using the columns of the positive square roots of the Choi matrices. Let $p_n$ be the determinant polynomials on the coefficient space and $p$ their coefficientwise limit. By Lemma 5, $p$ is nonzero.

For each member of the sequence $I_r$ is outside the closed convex cone generated by
$$
                       zz^*,\qquad p_n(z)=0 .
$$
Indeed a representation of $I_r$ as a sum of these projectors would furnish a singular Kraus decomposition by taking the indicated linear combinations. Closedness follows by restricting to unit $z$, taking the compact convex hull in the trace-one hyperplane and then the cone. By separation there are Hermitian $H_n$ of Hilbert–Schmidt norm one such that
$$
                \operatorname{tr}H_n<0,\qquad
                z^*H_n z\ge0 \quad(p_n(z)=0).
$$
Pass to a limit $H$ of norm one and trace at most zero. It is nonnegative on the zero set of $p$. In fact for $p(z)=0$ choose $w$ with $p(w)\ne0$. The one-variable polynomials $p_n(z+tw)$ have roots approaching zero by continuity of the roots of a polynomial of fixed degree with nonvanishing limiting leading coefficient.

Now take $U,V$ for the limiting product kernel. Since every point of $U$ and $U^\perp$ is a zero of $p$, both diagonal compressions of $H$ are positive semidefinite. Their traces sum to at most zero, hence both vanish. The nonzero eigenvalues of $H$ thus come in opposite pairs. There can be only one negative eigenvalue, since any complex two-dimensional subspace contains a nonzero zero of a homogeneous polynomial of positive degree. There must be one since $H$ has norm one. In suitable coordinates $(u,v,w)$ we therefore have
$$
                  z^*Hz=\sigma(|u|^2-|v|^2),\qquad \sigma>0.
$$
For every fixed $(u,v)$ with $|v|>|u|$, $p(u,v,w)$ has no zero as a polynomial in $w$. Over $\mathbb C$ this forces it to be constant in $w$, by restricting a nonconstant polynomial to a suitable line. Every coefficient involving $w$ then vanishes on an open set of $(u,v)$ and hence identically. This contradicts Corollary 4. $\square$

## 5. Contracting and dropping dimension

**Scaling.** Every strictly positivity improving CP map $T$ on $M_d$ can be made doubly stochastic by invertible input and output filters. To see this minimize $\log\det T(X)$ for $X>0$, $\det X=1$. By compactness of the unit sphere $T(X)\ge c\operatorname{tr}(X)I$ for some $c>0$, so sublevel sets on this constraint are compact. At a minimizer the derivative equation gives
$$
                  T^\dagger(T(X)^{-1})=\lambda X^{-1}.
$$
Pairing with $X$ yields $\lambda=1$. Thus
$$
               Y\mapsto T(X)^{-1/2} T(X^{1/2}Y X^{1/2})T(X)^{-1/2}
$$
is doubly stochastic. These filters preserve PPT and Schmidt number in both directions.

**Long runs of maximal Schmidt number.** For each $d\ge3$ there is a finite $b_d$ such that a product of $b_d$ PPT maps of Schmidt number $d$ on $M_d$ is EB. This is vacuous if no such maps exist. Otherwise scale each map separately as above. Between the scaled factors arbitrary invertible filters may remain. We take $0<\eta=\eta_d<1$ in (7).

Every scaled factor $S$ satisfies
$$
           \eta\operatorname{tr}(X)I\le S(X)\le\operatorname{tr}(X)I
              \quad (X\ge0),
$$
the second bound by trace preservation. For nonzero positive inputs $A,B$ we thus have $aS(B)\le S(A)\le bS(B)$ with $b/a\le\eta^{-2}$ for some $0<a\le b$. Subsequently, if $aB\le A\le bB$, any invertible filter preserves those inequalities. For a scaled factor $S$ put $c=\operatorname{tr}(A)/\operatorname{tr}(B)$. Applying the bounds to $A-aB$ and $bB-A$ gives
$$
 (a+\eta(c-a)) S(B)\le S(A)\le (b-\eta(b-c)) S(B).
$$
The width $b-a$ decreases by the factor $1-\eta$, while the lower bound $a$ can only increase. Thus after $l$ scaled factors the final relative width is at most
$$
                (b-a)/a\le(\eta^{-2}-1)(1-\eta)^{l-1}.              \tag{8}
$$
This holds also with arbitrary invertible filters at the two ends.

Scale the entire product to a doubly stochastic map $P$, possible since the composition is strictly positivity improving. Apply (8) to inputs $xx^*$ for a unit $x$ and $I/d$. The outputs have trace one and the second is $I/d$, so $a\le1\le b$. As $l\to\infty$ all such $P$ approach the depolarizing map $X\mapsto\operatorname{tr}(X)I/d$ uniformly on pure inputs. This implies convergence in the finite-dimensional space of maps since rank-one projectors span.

The depolarizing map is interior to the EB cone in the space of Hermiticity-preserving maps. For instance, use the finite family of local rank-one projectors on basis vectors and normalized pairwise sums and differences with relative phases $1$ and $i$. They span the Hermitian matrices and sum to a positive multiple of the identity. Their tensor products therefore span and give a strictly positive combination for the depolarizing Choi matrix. Small Hermitian perturbations remain in that cone by adjusting coefficients on a basis. Consequently some $b_d$ ensures EB, which persists upon undoing the endpoint scaling.

**Proof of Theorem A.** We can pad smaller systems by zero corners to work throughout on $M_d$. For $d=1,2$ use $N(d)=1$, by the classical Peres–Horodecki separability criterion for two qubits. Proceed by induction. Call a link low if its Schmidt number is at most $d-1$. A non-EB chain cannot have $b_d$ consecutive links that are not low, since composing an EB map on either side by CP maps preserves EB.

Write $q=N(d-1)$. If there are $2q+1$ low links, choose every other one among the first $2q+1$, obtaining $q+1$ selected links with at least one unselected link between each successive pair. Expand the selected links in Kraus matrices and fix one matrix per selected link. Each factors as $U_i V_i$ through $\mathbb C^{d-1}$. In each of the $q$ gaps the composite is PPT, and preceding it by the single Kraus matrix $U_i$ and following it by $V_{i+1}$ gives a PPT map on $M_{d-1}$. By induction their product is EB. The two outside pieces, including $V_1$ and $U_{q+1}$, preserve EB. Summing over the choices shows the whole chain is EB.

With at most $2q$ low links a non-EB chain thus has length at most $2q+(2q+1)(b_d-1)$. This proves the theorem with
$$
                          N(d)=(2N(d-1)+1)b_d .
$$
$\square$

**Effectivity and limitations.** This proves a finite uniform bound, without a useful numerical estimate of the compactness constant in Theorem C. The exact worst-case length is computable in principle for each $d$. Test successive lengths for the universal assertion over arbitrary tuples of PPT Choi matrices using quantifier elimination over the reals. Membership in the separable cone is a finite polynomial feasibility assertion, since at most $d^4$ unnormalized rank-one product summands suffice by conic Carathéodory. Composition is polynomial in matrix entries, and Theorem A ensures termination. The [subsequent all-dimensional proof](ppt-six.md) shows that the maximal-Schmidt-number branch is never needed. The explicit improved bound is given in the [guide](README.md).

