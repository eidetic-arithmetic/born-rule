# Entanglement through arbitrarily many PPT links

Research manuscript, December 13, 2026.

**Theorem.** For every positive integer $k$ there is a finite-dimensional PPT channel $\Theta$ such that $\Theta^k$ is not entanglement breaking and $\Theta^{k+1}$ sends every state to a fixed pure state. Equivalently for the unboundedness claim, there is no dimension-independent bound on the length of compositions of PPT maps needed to ensure entanglement breaking.

We give a proof by amplifying a finite steering experiment. A different dimension may be needed for every length. The construction poses no obstacle to eventual entanglement breaking in fixed settings where this is known.

Use the conventions of [the cube paper](ppt-cube.md). In particular, a PPT map is completely positive and remains so after transposing its output. We allow rectangular maps without normalization during the construction. We use exactly the two-link dimension-ten data (1) there from the September 27 [OpenAI paper](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Entanglement-with-zero-distillable-secret-key-in-local-dimension-ten-September-27-2026/paper.pdf), and the linear algebra of [Lemma 1 in the fifth-power paper](ppt-fifth.md). We recall the precise inputs below.

## 1. The inductive assertion

A CP map $S:\mathcal L(A)\to\mathcal L(B)$ has an experiment with parameters $(h,r,\lambda)$ if there is a unit vector $f\in B$ with $f^*S(I)f=1$ and there are $h$ POVMs $(D_{j,p})_{p=0}^r$ on $A$, indexed by $j\in[h]$, such that

* for every $v\in B$ with $f^*v\ne0$, there is a $j$ for which
  $v\notin\operatorname{ran}S(D_{j,p})$ for **all** $1\le p\le r$;
* for every $j$, $f^*S(D_{j,0})f\le\lambda$.

Outcome zero is a failure. We take $h\ge 2$ by repetition if necessary, and $r\ge1$. Rescaling a nonzero expectation to one is harmless.

**Increment lemma.** For each $r$ there is an integer $c=c(r)$ such that for every $a>0$ there is $b=b(r,a)>0$ with the following property. Given an experiment $(h,r,\lambda)$ for $S$ with $\lambda\le h^{-b}$, there are $n$, a PPT map $G$ into $\mathcal L(A^{\otimes n})$, and $h'\ge2$ such that $S^{\otimes n}\circ G$ has an experiment $(h',c,(h')^{-a})$.

The order of the bounds matters. Neither $c$ nor $b$ depends on the number of settings $h$ or the dimensions. Thus we can prescribe an arbitrary **finite** number of increments by choosing the exponents backwards, once the starting outcome count is known.

For the start, Theorem B of the cube paper applied to OpenAI's two-map example gives a finite experiment with $\lambda=0$, by adjoining a zero failure outcome. Indeed the twenty kernel products, with any ten vectors on either side independent, imply the eligible inputs span the input space for every nonzero output direction. Hence a finite tensor power of that composite has ordinary POVMs excluding every nonzero output direction. Its two constituent tensor powers are PPT. Choose any $f$ with positive expectation and normalize.

The proof of the increment has three main parts.

1. Encode the old $h$ settings by one PPT map on $M$ copies. We arrange that just **two** coherent sums with the right incidence recover a common direction with polynomial cost.
2. Given an arbitrary tensor on $m$ blocks of $M$ outputs, obtain $c$ simultaneous sequences of kernel tests with repeated recovery in most columns. A classical conditioning argument will meet all the tensor constraints using $M$ only polynomial in $h$. The value of $m$ can then grow without bound.
3. Turn the sequences into an experiment on $m$ blocks with failure much smaller than the inverse setting count. Here we use simultaneous near-intersections of tensor subspaces.

## 2. One common direction from two questions

Choose a square $M=P^2$ with $P\ge16h(h+1)$. Additional polynomial lower bounds on $M$ will be imposed in Section 3. Think of $M$ slots as lines $l=(u,v)\in[P]^2$. The $h$ questions $q=(l,j)$ in slot $l$ are incident to the vertices
$$
                 \nu(q)=(j,ju+v),\qquad j\in[h].
$$
There are at most $h(h+1)P\le M/16$ vertices. Any two distinct vertices occur together in at most one slot. Write $N=Mh$ and assign distinct slopes $s_q$ from $\{d/(10N^2):d\in[N]\}$ to all the questions.

In a real Euclidean space take unit vectors $g_\nu$ whose off-diagonal inner product is $-s_qs_{q'}$ if the two vertices occur together as $q,q'$ in a slot and zero otherwise. This Gram matrix exists by strict diagonal dominance, since there are at most $N$ vertices and all slopes are at most $1/(10N)$. Take a further unit $e_*$ orthogonal to these vectors. Put
$$
                    u_q=g_{\nu(q)}+s_qe_* .
$$
Within a slot the $u_q$ are orthogonal and $1\le\|u_q\|^2\le2$. Whenever $q,q'$ are distinct incidences of one vertex, we have
$$
                 e_*=\frac{u_q-u_{q'}}{s_q-s_{q'}},
            \qquad |s_q-s_{q'}|^{-1}\le10N^2 .                   \tag{1}
$$

Use the PPT encoder of Theorem C of the cube paper with these vectors. Explicitly, take a common Naimark dilation of the $h$ POVMs by projections on a larger space with common compression isometry. Denote by $R_{q,p}$ the corresponding projection acting in slot $l$ of the dilated tensor power, identity elsewhere. On the input $C$ with orthonormal basis $d_{q,p}$ ($0\le p\le r$), the dilated encoder sends matrix units to
$$
       |d_{q,p}\rangle\langle d_{q',p'}|
       \ \longmapsto\
        \langle u_q,u_{q'}\rangle R_{q,p}R_{q',p'} .
$$
Its Choi matrix is the operator Gram matrix of $\xi\mapsto u_q\otimes R_{q,p}\xi$. It is invariant under input transpose, since the projections commute whenever the scalar is nonzero. Compress to $A^{\otimes M}$ by the tensor of the dilation isometries, giving a PPT map $G_0$.

Let $T=S^{\otimes M}\circ G_0$, $F=f^{\otimes M}$ and $\rho=T^\dagger(P_F)$, with $P_F=FF^*$. Write $\phi_q=\sum_{p=0}^r d_{q,p}$. Directly,
$$
\begin{aligned}
 T(d_{q,p}d_{q,p}^*)&=\|u_q\|^2 S(I)^{\otimes(l-1)}
 \otimes S(D_{j,p})\otimes S(I)^{\otimes(M-l)},\\
 T(\phi_q\phi_{q'}^*)&=\langle u_q,u_{q'}\rangle S(I)^{\otimes M}.
\end{aligned}                                                        \tag{2}
$$
Identify slots with $[M]$ in any fixed order. In the seminorm $\|x\|_\rho^2=x^*\rho x$, real linear combinations of the $\phi_q$ have exactly the norms of the same combinations of $u_q$. In particular, choose any lift $e_0=(\phi_q-\phi_{q'})/(s_q-s_{q'})$ in (1). Then $\|e_0\|_\rho=1$, and all such lifts agree modulo $\ker\rho$. The failure coordinates satisfy $\|d_{q,0}\|_\rho^2\le2\lambda$.

Call a set of ordinary letters $(l,j,p)$ **complete** if it contains every ordinary outcome for each of two questions $q,q'$ as in (1). For every such set the span of the corresponding $d_{q,p}$ comes within
$$
                        30 N^2\sqrt{\lambda}                         \tag{3}
$$
of $e_0$ in the seminorm, by deleting the two failure terms from the lift. The next part will arrange this completeness even after retaining an arbitrary fixed positive fraction of the rows of a test array.


## 3. Sampling simultaneous kernel tests

Let $K_{j,p}=\ker S(D_{j,p})$ for ordinary outcomes $p$. To a letter $\ell=(l,j,p)$ associate the projection $\Pi_\ell$ onto $K_{j,p}$ in slot $l$ of $B^{\otimes M}$, with identity in the other slots. Also use a blank letter $*$ with projection $I$ and no associated input coordinate.

**Array lemma.** For each $r$ one can choose $c=c(r)$ and $M=M(h,r)$ as above with $M\le h^{C_r}$, for a constant depending only on $r$. For every sufficiently large $m$ and every $y\in(B^{\otimes M})^{\otimes m}$ with $(F^{\otimes m})^*y\ne0$, there is an array $(\ell_{it})_{i\in[c],\,t\in[m]}$ of ordinary letters or blanks satisfying

$$
       \left(\bigotimes_{t=1}^m \Pi_{\ell_{it}}\right)y\ne0
                \qquad(i\in[c]),                                      \tag{4}
$$
and for every subset $I\subset[c]$ of size at least $c/100$, the letters in rows $I$ are complete in at least $3m/4$ columns. Blanks contribute nothing to completeness.

**Proof.** Fix $c$ sufficiently large in terms of $r$ that
$$
        2r(1-1/(2r))^{c/100}\le2^{-16}.
$$
Prescribe a type in $\{1,2\}\times[r]$ for each of the $c$ rows at each column so that every $I$ as in the statement sees all types in at least $7m/8$ columns. This is possible for large $m$. With independent uniform types the probability for one $I$ to miss some type at a given column is at most $2^{-16}$. A union bound over subsets of columns and over $I$ bounds the failure probability by $2^c2^m(2^{-16})^{m/8}$.

### A probability space from the tensor

There are $mM$ individual slots partitioned into $m$ columns. Use symbols $0$ and $(j,p)\in[h]\times[r]$ in each slot. Here **symbol $0$ means the projection onto $\mathbb C f$**, unrelated to the failure outcome. Symbol $(j,p)$ means the orthogonal projection onto $K_{j,p}$. Call a full string legal when the tensor product of its projections does not annihilate $y$. The all-zero string is legal. Put $L=hr$, $\kappa=(2L)^{-10^7}$. Give legal strings probability proportional to $\kappa^{\#\text{nonzero symbols}}$ and illegal strings probability zero. Denote the resulting random symbols by $X_s$, indexing slots by $s$.

There are two useful properties.

* The expected number of nonzero symbols is at most $10^{-7}mM$. Indeed the entropy of the law is the log of its normalizing sum plus the expected number times $\log(1/\kappa)$. The log of the sum is nonnegative and the entropy is at most $mM\log(1+L)$.
* In any slot $s$, for every fixed choice of all other symbols admitting symbol zero there, **some** $j$ admits all $r$ symbols $(j,p)$ there. Apply the other projections to $y$ and contract their slots by a functional leaving a vector $v$ at $s$ with $f^*v\ne0$. The old experiment supplies $j$, since exclusion from the range of a positive matrix is exactly nonzero projection onto its kernel.

In particular, after conditioning on values of any other slots, if $\Pr(X_s=0)\ge1/2$ then for some $j_s$
$$
                   \Pr(X_s=(j_s,p))\ge\gamma=\kappa/(2h)
                    \qquad(p\in[r]).                                 \tag{5}
$$
Indeed partition the strings having a zero at $s$ by a choice of the admissible $j$. Replacing that zero by $(j,p)$ on the heaviest part is injective for each $p$, preserves legality and multiplies weight by $\kappa$.

### Conditioning on a few symbols

We detail the entropy argument since independence across tensor slots is unavailable. For $k$ from $0$ to $K=\lfloor M/8\rfloor$ expose a uniform ordered sample of $k$ distinct slots in each column and their values, independently choosing the slot orders in different columns. Write $H_k$ for the expected entropy of a uniformly chosen remaining slot in a uniformly chosen column under the conditional law. Entropies are in natural units.

For $k<K$, the drop $H_k-H_{k+1}$ is at least the expected mutual information of a uniformly chosen ordered pair of distinct remaining slots in a uniformly chosen column under the conditional law. To see this, first choose the next exposed slot in each column and the still unexposed test slot in the chosen column. Before seeing their values the test slot is uniform among the remaining slots. Learning the next value in its own column reduces its entropy in expectation by the stated mutual information. Learning the other columns' next values can only reduce entropy further in expectation. Thus some $k<K$ has expected average pair mutual information at most $\log(1+L)/K$.

For each realized conditioning at this $k$, put
$$
 \delta_{st}=\|\Pr(X_s,X_t)-\Pr(X_s)\otimes\Pr(X_t)\|_{\rm TV}
$$
for distinct unexposed slots, using the conditional probabilities and half the $\ell^1$ norm. By the entropy bound and Cauchy–Schwarz, the expected average of $\delta_{st}$ over the ordered pairs within columns is at most
$$
                      \sqrt{\log(1+L)/K}.                              \tag{6}
$$
Here $\|p-q\|_{\rm TV}\le\sqrt{D(p\|q)}$ follows by Cauchy–Schwarz on the square roots and $\sum(\sqrt p-\sqrt q)^2\le D(p\|q)$, the latter by $-\log x\ge1-x$ applied to $\sqrt{q/p}$.

### Matching questions across independent rows

Fix the exposed positions and values for now. In each column call an unexposed slot good when its conditional probability of zero is at least $1/2$. The expected number of unexposed slots that fail this test, summed over all columns, is at most $2\cdot10^{-7}mM$ by the nonzero count above and total expectation. Thus in expectation a fraction at most $8\cdot10^{-7}$ of columns have fewer than $M/2$ good slots, since at most $M/8$ were exposed per column.

For a column with at least $M/2$ good slots, choose $j_s$ as in (5) at each good slot $s$. The selected questions $(s,j_s)$ occupy at most $M/16$ vertices of the incidence construction. Pair distinct slots of the same vertex as long as possible, leaving at most $M/16$ unpaired. This gives a list of $d\ge M/8$ disjoint pairs, ordering each pair arbitrarily.

Draw $c$ independent full strings from the conditional law. For an ordered pair $(s_1,s_2)$ in the list, say it succeeds if every row with prescribed type $(b,p)$ at this column has symbol $(j_{s_b},p)$ at slot $s_b$ in its string. Each row asks for just **one** symbol. Consequently each pair has probability at least $\gamma^c$ of success. For distinct pairs $(s_1,s_2),(t_1,t_2)$ the absolute covariance of their success indicators is at most
$$
                      c(\delta_{s_1t_1}+\delta_{s_2t_2}).
$$
In fact the joint success probability is a product over rows of two-slot probabilities, while the product of the success probabilities uses the corresponding marginal products. Telescope the difference, using that each factor lies in $[0,1]$.

Let $\bar\delta$ be the average over ordered distinct unexposed slot pairs in this column. By disjointness of the matched pairs, the variance of the number of successes is at most $d+2cM^2\bar\delta$. Its mean is at least $d\gamma^c$. Chebyshev's inequality bounds the probability of no successes by
$$
                 \gamma^{-2c}(8/M+128c\bar\delta).
$$
Choose $M=P^2$ sufficiently large, satisfying the incidence bound in Section 2 and
$$
       \gamma^{-2c}\left(8/M+128c\sqrt{\log(1+L)/K}\right)<1/16.
$$
A square at most $h^{C_r}$ suffices, since $c$ depends only on $r$, $h\ge2$, and $\gamma^{-1}$ is polynomial in $h$ for fixed $r$. By (6), including columns with too few good slots, the expected fraction of unusable columns is less than $1/8$. Fix one conditioning and draw of the $c$ strings with at most $m/8$ unusable columns.

Leave blanks throughout the unusable columns. In a usable column choose a successful pair and assign each row of type $(b,p)$ the ordinary letter $(s_b,j_{s_b},p)$. Each row retains only projections present in its own legal full string, dropping all other projections. Thus (4) holds since projections in distinct slots commute. For every $I$ in the statement, at least $7m/8-m/8$ columns are usable and contain all prescribed types among those rows. In them the letters from $I$ are complete. This proves the lemma. $\square$


## 4. Turning approximate recovery into a small failure probability

We first give the precise variant of [the simultaneous near-intersection lemma](ppt-fifth.md#1-simultaneous-near-intersections) that we use. Fix $c$ and a finite alphabet of orthogonal projections on a finite-dimensional Hilbert space. For an array of such projections $Q_{it}$ write
$$
       Q_i=\bigotimes_{t=1}^m Q_{it},\qquad
       H_{I,t}=\bigcap_{i\in I}\operatorname{ran}Q_{it}.
$$
Write $P_H$ for the orthogonal projector on a subspace $H$. Suppose $R$ is a density matrix and $0<\beta<1$. Assume that for every $|I|\ge c/100$ one has
$$
                 \operatorname{Tr}(R P_{H_{I,t}})\le\beta
                  \quad\text{at least }3m/4\text{ times}.             \tag{7}
$$
For all sufficiently large $m$, uniformly over the arrays, there is a POVM $(L,D_1,\ldots,D_c)$ such that
$$
               Q_iD_i=0,\qquad
               \operatorname{Tr}(R^{\otimes m} L)
                    \le 2^{c+1}2^m\beta^{m/2}.                       \tag{8}
$$

Indeed the proof of Lemma 1 there uses orthogonality to the distinguished vector only to deduce its stated range inclusion for $L$. Without that step it gives the POVM and the decomposition
$$
 \operatorname{ran}L=\sum_{|I|\ge c/100} V_I,\qquad
 V_I\subseteq\mathcal K_I,
$$
where $\mathcal K_I$ is spanned by tensors with at most $m/4$ factors outside their respective $H_{I,t}$. Equation (3) there gives $L\le2\sum_{|I|\ge c/100}P_{\mathcal K_I}$ for large $m$. In fact the map adding the $V_I$ components has smallest singular value at least $1/\sqrt2$, so its product with its adjoint dominates $L/2$. To bound the $R^{\otimes m}$ probability of $\mathcal K_I$, measure membership in $H_{I,t}$ in each slot. At least $m/2$ of the positions in (7) must register membership, an event of probability at most $2^m\beta^{m/2}$ by independence and a union bound. This proves (8).

### A single filter for all complete sets

Fix the positive upper bound $\lambda_0=h^{-b}$ on $\lambda$, where $b>0$ will be large. In Section 2 put $H=\rho+\epsilon I_C$ with $\epsilon>0$ so small that
$$
           1\le\|H^{1/2}e_0\|\le\sqrt2
$$
and for every complete set there is a linear combination $v$ of its ordinary coordinates with
$$
              \|H^{1/2}(e_0-v)\|\le31N^2\sqrt{\lambda_0}.
$$
This follows from (3) by continuity and finiteness, even if $\lambda=0$. Put
$$
 e=\frac{H^{1/2}e_0}{\|H^{1/2}e_0\|},\qquad
 \tau=\sqrt{\lambda_0},\qquad W=P_e+\tau(I-P_e),\qquad
 V=H^{-1/2}W^{1/2}.
$$
Use the CP map
$$
     T_1(X)=T(VXV^*)/s,\qquad s=\operatorname{Tr}(V^*\rho V).
$$
Then $V^*\rho V\le W$ and its expectation at $e$ is $\|H^{1/2}e_0\|^{-2}\ge1/2$. Thus $s\ge1/2$ and $R=T_1^\dagger(P_F)$ is a density matrix bounded by $2W$.

For an ordinary letter $\ell$ write $d_\ell$ for its coordinate and put $Q_\ell$ equal to the projection onto $(V^{-1}d_\ell)^\perp$. Set $Q_*=I$. If a set of letters is complete and $U$ is the intersection of their projection ranges, then
$$
            \|P_U e\|\le31N^2\sqrt{\lambda_0/\tau}.
$$
Indeed $W^{-1/2}$ fixes $e$ and has norm $\tau^{-1/2}$. Apply it to the approximation by $H^{1/2}v/\|H^{1/2}e_0\|$, which becomes a linear combination of the $V^{-1}d_\ell$. Hence
$$
   \operatorname{Tr}(R P_U)\le 2(\|P_Ue\|^2+\tau\dim C)
      \le \beta:=2(31^2N^4+N(r+1))\sqrt{\lambda_0}.                  \tag{9}
$$
This is the only point at which a small but nonzero previous failure enters the near-intersection estimate.

### The new experiment

Take as settings all arrays in the array lemma having the completeness property for every large $I$, whether or not they were generated by its probability argument. For large $m$ there is at least one, and after repeating a setting if necessary the count satisfies
$$
              2\le h'\le(Mhr+1)^{cm}\le h^{A_r m}                    \tag{10}
$$
with $A_r$ independent of $h$. For each array apply (8) to $Q_{it}=Q_{\ell_{it}}$. Condition (7) follows from the completeness property and (9). The effect $L$ is the new failure outcome.

For $y$ as in the array lemma choose its array satisfying (4). Each ordinary row $i$ has
$$
          \operatorname{ran}T_1^{\otimes m}(D_i)
              \ \subseteq\ \ker\left(\bigotimes_t\Pi_{\ell_{it}}\right).
                                                                         \tag{11}
$$
For a single ordinary letter, (2) gives $\Pi_\ell T(d_\ell d_\ell^*)=0$. Thus each Kraus matrix for $T_1$ maps $V^{-1}d_\ell$ into $\ker\Pi_\ell$. By (8), $D_i$ is supported on the orthogonal complement of the range of $\bigotimes_t Q_{\ell_{it}}$. This complement is spanned by tensors having at least one designated ordinary slot in $\mathbb C V^{-1}d_{\ell_{it}}$. Applying any tensor product Kraus matrix proves (11), including the case of a row of blanks where $D_i=0$. By (4), $y$ lies outside all the ranges in (11).

Finally choose $b=b(r,a)$ large enough that $\beta<1$ and
$$
                         4\sqrt\beta\le h^{-A_r a}.
$$
This is possible uniformly for $h\ge2$ because $N=Mh\le h^{C_r+1}$, and $A_r,C_r$ were fixed independently of $b$. For sufficiently large $m$, the bound in (8) is at most $(4\sqrt\beta)^m\le (h')^{-a}$. The normalization at $F^{\otimes m}$ holds because $R$ has trace one. We have obtained the experiment for $T_1^{\otimes m}$. This map is $S^{\otimes Mm}$ preceded by a PPT map, absorbing the filter and the positive scalar into each copy of $G_0$. This proves the increment lemma. $\square$

## 5. Reading out entanglement and assembling the channel

For each $r$ a sufficiently high exponent $a_*(r)$ in $\lambda\le h^{-a_*(r)}$ suffices for one final encoder $G_0$ in Section 2 to give an entangled $J(T)$. Use $P=16h(h+1)$ here. We include the argument to separate the probabilistic induction from its final witness.

Suppose $x\otimes y$ is a product in the Choi range with $F^*y\ne0$. For each slot $l$ contract all the other slots of $y$ against $f$. This gives a vector seen by $f$, so some $j_l$ excludes it at every ordinary outcome. By the first formula in (2), $d_{(l,j_l),p}^*x=0$ for all ordinary $p$. Indeed the Choi matrix dominates a positive multiple of the projector of the product, and compression at that coordinate would otherwise place the contracted vector in the excluded range.

Among these $M$ questions there are two $q,q'$ at one vertex. All lifts of (1) to coherent sums agree on $x$. To see this, a difference of such lifts is a real linear combination $w$ of $\phi_q$ with corresponding combination of $u_q$ zero. By (2), $T(ww^*)=0$, whence $w\otimes B^{\otimes M}$ lies in the Choi kernel, using reality of $w$. Consequently
$$
 |e_0^*x|^2 |F^*y|^2
   \le 200 N^4\sum_q |d_{q,0}^*x|^2 |F^*y|^2
$$
by the two vanishing families and (1). This also holds when $F^*y=0$. A separable decomposition would give, on summing,
$$
                  1=\|e_0\|_\rho^2\le 400N^5\lambda,
$$
which is impossible with $a_*(r)$ sufficiently large, as $N$ here is polynomial in $h$.

For $k\ge3$ start with the two-link experiment in Section 1. Use $k-3$ increments followed by one final encoder. More precisely the successive outcome counts are determined forwards by $r\mapsto c(r)$. Starting at the last such count with its required exponent $a_*$, choose all earlier exponents backwards by the increment lemma. The initial experiment meets any exponent since it has zero failure. Tensor powers preserve the number of PPT links and the encoder adds one. This gives a nonseparable Choi matrix after $k$ links. Shorter lengths also follow by taking initial segments, since once a Choi matrix is separable it stays separable under any subsequent CP maps on the output.

Use the block channel of Section 3 of the cube paper. It measures the position on the chain, sends a suitably small positive multiple of each map to the next block and all leftover probability to an absorbing one-dimensional flag. The final block goes to the flag as well. Every branch is PPT. At time $k$ local compression to the first and last blocks gives a positive multiple of the constructed composite, and at time $k+1$ all mass is in the flag. This proves the theorem. $\square$

For $k\ge2$, grouping the links into two and applying OpenAI Theorem 5.3 as in the cube paper also gives the uniform $1/5$ unhalved trace-norm obstruction to distilling a secret bit from the normalized Choi state of $\Theta^k$ in that paper's protocol model.

The key distinction in the induction is between the number of simultaneous tests and the number of possible settings. The sampling argument keeps the former bounded in terms of the previous outcome count alone. It permits the settings to proliferate while the suppression of the failure can be arranged faster, for any prescribed finite number of iterations.

