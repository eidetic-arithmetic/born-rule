# Five PPT links via near-intersections of tensor subspaces

Research manuscript, December 13, 2026. Use the conventions and the upstream input of [the three-link construction](ppt-cube.md).

**Theorem.** There is a finite-dimensional PPT channel whose fifth iterate is entangled in Choi form and whose sixth iterate is constant.

We prove a more general extension principle. Let $T:\mathcal L(A)\to\mathcal L(B)$ be completely positive, and suppose there are unit vectors $e\in A,f\in B$ with $s=f^*T(P_e)f>0$ and a finite family of unit pairs $(a_i,b_i)$ satisfying
$$
 T(P_{a_i}) b_i=0,\qquad
 e\in\operatorname{span}\{a_i:b_i^*v\ne0\}\quad\text{for every }v\text{ with }f^*v\ne0. \tag{1}
$$
Here and below $P_x=xx^*$ for a unit vector $x$. This assumption asks the eligible inputs to span just one direction. Those spaces can have common intersection of dimension one even when $A$ is enormous.

**Extension principle.** Under (1), there are a finite $n$ and a PPT map $G$ into $\mathcal L(A^{\otimes n})$ such that $J(T^{\otimes n}\circ G)$ is nonseparable.

The difficulty is a genuine change of hypothesis. In [the directional lemma](ppt-fourth.md), the spanning condition is for the entire input, making an exact exclusion experiment possible. Here the experiment has a failure outcome. To beat the number of possible settings it will be important that, before choosing an arbitrarily large exponential rate of decay for that failure, we fix a bound for the exponential growth rate of the number of settings.

## 1. Simultaneous near-intersections

We record the linear algebra in a form independent of quantum channels. Fix a finite family of orthogonal projections acting on a single finite-dimensional Hilbert space $A$. For a fixed integer $c$, consider any array $(Q_{pj})$ of these projections, $p\in[c]$, $j\in[m]$. Write
$$
 Q_p=\bigotimes_{j=1}^m Q_{pj}.
$$
For $I\subset[c]$ define $H_{I,j}=\bigcap_{p\in I}\operatorname{ran} Q_{pj}$, taking $H_{\varnothing,j}=A$. Fix a unit $e\in A$.

**Lemma 1.** Suppose that for each $I$ of cardinality at least $c/100$ one has $H_{I,j}\perp e$ for at least $3m/4$ positions $j$. Then, for all sufficiently large $m$, uniformly in the array, there are positive matrices $D_1,\ldots,D_c$ and an orthogonal projection $L$ such that
$$
 L+\sum_{p=1}^cD_p=I_{A^{\otimes m}},\qquad Q_pD_p=0.
$$
The range of $L$ is contained in the span of tensors with at least $m/2$ slots in $e^\perp$.

**Proof.** For an index set $I$, let $\mathcal K_I$ be the subspace of tensors having all but at most $t_{|I|}$ entries in the corresponding $H_{I,j}$, taking linear spans. Its projector is the sum of the orthogonal tensor sectors for $H_{I,j}\oplus H_{I,j}^\perp$ with at most that many exceptions. Take $t_0=t_1=0$, and for $2\le i\le c$ take $t_i=\lfloor\alpha_i m\rfloor$ with
$$
 0<\alpha_2<\cdots<\alpha_c\le1/4 .
$$
Take $c\ge 2$ here, as in our application. We specify the gaps between these constants below. Denote the orthogonal projection onto $\mathcal K_I$ by $K_I$.

For comparable index sets their projections commute, by nesting in each slot. For incomparable $I,J$ and $U=I\cup J$ we claim
$$
 \|K_I K_J (1-K_U)\|\longrightarrow0 \tag{2}
$$
uniformly. Work in a tensor sector for $H_{U,j}\oplus H_{U,j}^\perp$ with $d>t_{|U|}$ slots in the second summand. This decomposition is preserved by $K_I,K_J$. At each of these $d$ slots, projection first onto $H_{J,j}$ then onto $H_{I,j}$, restricted to $H_{U,j}^\perp$, has norm bounded by some $\rho<1$. Equality in norm one would give a common unit vector there and there are only finitely many possibilities. We may take $0<\rho<1$. Expanding the two sector sums gives on this sector an upper bound
$$
 \left(\sum_{k=0}^{t_{|I|}}\binom dk\right)
 \left(\sum_{k=0}^{t_{|J|}}\binom dk\right)
 \rho^{d-t_{|I|}-t_{|J|}} .
$$
Choose $0<\xi<1/4$ so that $2H(\xi)+(1-2\xi)\log\rho<0$, with $H(x)=-x\log x-(1-x)\log(1-x)$. Fix $\alpha_c=1/4$ and successively take $\alpha_{i-1}\le\xi\alpha_i$ down to $i=3$. Then both binomial sums are at most $\exp(dH(\xi))$ since $t_{|I|},t_{|J|}\le \xi d$. As $|U|\ge2$, $d$ grows at least linearly with $m$, proving (2).

Put
$$
 V_I=\mathcal K_I\cap\left(\sum_{J\supsetneq I}\mathcal K_J\right)^\perp .
$$
These spaces span the whole tensor power. Indeed each $K_I$ commutes with the projection onto the sum over strict supersets. Thus $\mathcal K_I$ is contained in $V_I$ plus that sum, and we can use descending induction starting with the full index set, ending with $\mathcal K_\varnothing=A^{\otimes m}$. Distinct $V_I$ are pairwise almost orthogonal uniformly as $m$ grows. For nested indices they are orthogonal, and for incomparable ones (2) applies since $V_I,V_J$ are orthogonal to $\mathcal K_U$. As $c$ stays fixed we have, for arbitrary $v_I\in V_I$,
$$
 \left\|\sum_I v_I\right\|^2=(1+o(1))\sum_I\|v_I\|^2. \tag{3}
$$
In particular this is a direct sum for large $m$.

The operator $Q_p=K_{\{p\}}$ preserves $V_I$ if $p\in I$, by the commutations already used. If $p\notin I$ it has norm $o(1)$ there, using (2) or orthogonality when $I=\varnothing$. Let $L$ be the orthogonal projection onto the sum of $V_I$ with $|I|\ge c/100$. Every such $V_I$ lies in $\mathcal K_I$, so at least $3m/4-m/4=m/2$ slots are in $e^\perp$ in each defining tensor. This gives the stated range condition.

The projections $Q_p$ need not commute with $L$. We need to remove $L$ while preserving exact kernel constraints. Let $E_p$ be the orthogonal projection onto $\operatorname{ran} Q_p\cap\operatorname{ran} L$. By (3), $Q_p$ maps any unit vector in $\operatorname{ran} L$ to within $o(1)$ of $\operatorname{ran} E_p$, since each large $V_I$ either is preserved or is mapped to norm $o(1)$ on its unit ball. Thus
$$
 \|(Q_p-E_p)L\|=o(1).
$$
Write $W=\ker L$ and let $R_p$ project onto the range of $(1-L)Q_p$ in $W$. On $\operatorname{ran}(Q_p-E_p)$ the map $1-L$ changes unit vectors by $o(1)$ and maps onto $\operatorname{ran}R_p$. Thus for $w\in W$,
$$
 \|R_p w\|\le (1+o(1))\|Q_p w\|.
$$
This follows by taking the supremum of $|\langle w,(1-L)v\rangle|/\|(1-L)v\|$ over unit $v$ in $\operatorname{ran}(Q_p-E_p)$, interpreting a zero space separately.

Decompose $w=\sum_I v_I$ as in (3). The sum of squared norms over large $I$ is $o(\|w\|^2)$ by orthogonality to their sum and (3) (or directly by the pairwise bounds). For each $p$, up to a vector of norm $o(\|w\|)$, $Q_pw=\sum_{I\ni p}Q_pv_I$. These summands remain in their respective $V_I$. Averaging the squared norm and using (3) gives
$$
 c^{-1}\sum_p\|R_p w\|^2
 \le c^{-1}\sum_I |I|\|v_I\|^2+o(\|w\|^2)
 \le (1/100+o(1))\|w\|^2.
$$

On $W$ let $P_p=I_W-R_p$ and $\mathcal E(X)=c^{-1}\sum_p P_p X P_p$. Expanding gives $\|\mathcal E-\mathrm{id}\|\le 3\|c^{-1}\sum_pR_p\|<1/2$ on Hermitian matrices in operator norm. The quadratic term is bounded by using $-\|X\|R_p\le R_p X R_p\le\|X\|R_p$. Hence $X=\mathcal E^{-1}(I_W)$ satisfies $\|X-I_W\|<1$ by the Neumann series. The positive matrices $D_p=c^{-1}P_pXP_p$ sum to $I_W$ and are supported in $W\cap\ker Q_p$ by the definition of $R_p$. Extend them by zero to finish. $\square$


## 2. Steering exclusion with a rare failure

Fix $T,e,f$ and the $N$ pairs in (1). For $0<\tau<1$ define
$$
 W=P_e+\tau(I-P_e),\qquad S(X)=T(W^{1/2}XW^{1/2}),\qquad s_W=f^*S(I)f\ge s.
$$
Write $f_m=f^{\otimes m}$. Constants $c,K$ in the next lemma are fixed before choosing the desired rate $A_0$.

**Lemma 2.** For some integers $c,K\ge2$, each $A_0>0$ permits a choice of $\tau$ such that, for all sufficiently large $m$, there are $h\le K^m$ POVMs on $A^{\otimes m}$, each with $c$ ordinary outcomes and one failure outcome, with the following properties. Write $D_{j,p}$ for the effects, using $p=0$ for failure.

1. For every $y\in B^{\otimes m}$ with $f_m^*y\ne0$, there is a setting $j$ for which $y\notin\operatorname{ran} S^{\otimes m}(D_{j,p})$ for **every** $p=1,\ldots,c$.
2. Every $j$ satisfies $f_m^* S^{\otimes m}(D_{j,0}) f_m\le e^{-A_0m}s_W^m$.

**Proof.** Given $y$ as in item 1, sample $c$ words in parallel, independently. Each word has length $m$. For a word with $d$ slots left let $v$ be the remaining tensor after contracting the chosen prefix against the corresponding $b_i$'s, starting with $v=y$. Use a uniform choice from those $i$ with $(b_i^*\otimes f_{d-1}^*)v\ne0$, with the usual empty-tensor convention. Throughout $f_d^*v\ne0$. By (1) applied to the contraction in the last $d-1$ slots, the eligible letters have $a_i$ spanning $e$. At the end, every word $w_p$ produced satisfies $b_{w_p}^*y\ne0$, where $b_{w_p}=\bigotimes_j b_{w_p(j)}$.

At a given column of this array, conditional on the past, the probability that the selected $a_i$ from rows in $I$ fail to span $e$ is at most
$$
 2^N(1-1/N)^{|I|}.
$$
In fact the selected letters would all lie in a subset of the alphabet failing to span $e$, and every row has conditional probability at least $1/N$ of avoiding each such subset. Choose $c$ large enough so that this bound is less than $2^{-8}$ if $|I|\ge c/100$. For fixed $I$ the probability of failure at more than $m/4$ positions is at most $2^m(2^{-8})^{m/4}$ by summing over position subsets and conditioning in order. The sum over the at most $2^c$ sets $I$ is less than one for large $m$. Thus there is an array satisfying the spanning condition on at least $3m/4$ positions for every such $I$.

Take as settings **all** arrays satisfying that spanning condition, whether obtained from this sampling procedure or not. There are at most $N^{cm}$. In Lemma 1 use
$$
 Q_{pj}=I-P_{\tilde a_{w_p(j)}},\qquad
 \tilde a_i=W^{-1/2}a_i/\|W^{-1/2}a_i\|.
$$
Spanning $e$ is unchanged by this transformation. For fixed $\tau$ the local projection alphabet is finite. Hence all these settings admit the conclusion of Lemma 1 simultaneously. Use its matrices as the ordinary outcomes and $L$ as failure. Since $S(P_{\tilde a_i})b_i=0$, every ordinary output annihilates $b_{w_p}$. Indeed the orthogonal complement of the range of $Q_p$ is spanned by tensors with at least one slot in the corresponding $\mathbb C\tilde a_i$. Every row of every tensor product Kraus matrix tested by $b_{w_p}^*$ vanishes on that span. For the array found for $y$, this proves item 1.

For item 2 put $R=S^\dagger(P_f)/s_W$, a density matrix on $A$. Its weight on $e^\perp$ is at most $\tau\,\operatorname{Tr}T^\dagger(P_f)/s$. By Lemma 1 the failure weight $\operatorname{Tr}(R^{\otimes m}L)$ is at most the binomial tail for at least $m/2$ slots there, hence at most
$$
 2^m\big(\tau\,\operatorname{Tr}T^\dagger(P_f)/s\big)^{m/2}
$$
for sufficiently small $\tau$. This gives any prescribed rate, while the count $K^m$ with $K=\max(2,N^c)$ was fixed first. $\square$

## 3. A robust code for the surviving questions

**Lemma 3.** For each $h\ge1$ there is a finite list of $M$ real orthonormal bases $(u_{lj})_{j=1}^h$ of $\mathbb R^h$, $1\le l\le M$, such that for every $z\in\mathbb C^h$ at least $M/2$ indices $l$ satisfy
$$
             |u_{lj}^{\mathsf t}z|\ge r_h\|z\|
             \quad(1\le j\le h),\qquad r_h=10^{-3} h^{-2}. \tag{4}
$$

**Proof.** A uniform unit vector $u$ in dimension $h\ge2$ satisfies $\Pr\{|u^{\mathsf t}z|<t\}\le 10\sqrt h\,t$ for unit complex $z$ and $t\le 1/4$. One of its real and imaginary components in the input $z$ has norm at least $1/\sqrt 2$. By rotation invariance use this real direction, writing the random vector as a standard real Gaussian divided by its length. The absolute value of the first Gaussian coordinate must be at most $2t$ times the length of the remaining coordinates. Independence, the bounded normal density and Cauchy–Schwarz give the claim. Thus a Haar basis satisfies the inequalities with $2r_h$ for fixed unit $z$ with probability exceeding $3/4$ by a union bound. Choose a finite $r_h$-net of complex unit vectors and take sufficiently many independent bases so that at least half work at each net point, by the law of large numbers. The net error costs at most $r_h$. Dimension one is immediate. $\square$


## 4. Coding the settings and proving the extension principle

Choose $A_0>4\log K+1$ and then $\tau,m$ as in Lemma 2. Use $h$ settings on a single block, write $S_m=S^{\otimes m}$, and take $M$ bases from Lemma 3. Use the PPT encoder from [Theorem C](ppt-cube.md), with $M$ slots in place of its $h$ slots, and include failure among the outcomes. For clarity the questions are $q=(l,j)$ and the input basis vectors are $d_{q,p}$, including $d_{q,0}$. On a common Naimark dilation of a block let $R_{q,p}$ be the projections implementing the $j$th POVM in slot $l$, with identity elsewhere. The encoder's dilated matrix units have images
$$
 (u_{lj}^{\mathsf t}u_{l'j'}) R_{q,p}R_{q',p'} .
$$
This is an operator Gram matrix, invariant under input transpose since the two projections commute whenever the scalar is nonzero. Compression by the common dilation isometry gives a PPT map $G_0$. Absorb the local filters $W^{1/2}$ into the output of $G_0$ to give $G$. Then
$$
 Z=J(T^{\otimes mM}\circ G)=J(S_m^{\otimes M}\circ G_0).
$$
Let $\phi_q=\sum_{p=0}^c d_{q,p}$, $C_{qq'}=u_q^{\mathsf t}u_{q'}$, $U$ the matrix of rows $u_q^{\mathsf t}$, and $g=f_{mM}$. Two compressions are
$$
 Z[\phi_q,\phi_{q'}]=C_{qq'} S_m(I)^{\otimes M},\qquad
 Z[d_{q,p},d_{q,p}]=S_m(I)^{\otimes(l-1)}
 \otimes S_m(D_{j,p})\otimes S_m(I)^{\otimes(M-l)},
$$
where $Z[a,b]=(\langle a|\otimes I)Z(|b\rangle\otimes I)$.

Consider any product vector $x\otimes y$ in the range of $Z$. Write $s_q=\phi_q^*x$. By the first compression $s=(s_q)_q$ is orthogonal to $\ker C$, so $s=Uz$ for some $z\in\mathbb C^h$. Suppose $g^*y\ne0$. For each slot $l$, contract the others against $f_m$ to obtain $y_l$, with $f_m^*y_l\ne0$. Lemma 2 gives $j_l$ such that this vector is outside the range at every ordinary outcome of measurement $j_l$. The second compression implies $d_{(l,j_l),p}^*x=0$ for $1\le p\le c$. Indeed $Z$ dominates a positive multiple of the projector of the product vector, and otherwise the contracted $y_l$ would be in the corresponding range. Hence $s_{(l,j_l)}=d_{(l,j_l),0}^*x$.

This forces the following inequality on every such product, also when $g^*y=0$:
$$
 \begin{aligned}
 \sum_q |d_{q,0}^*x|^2 |g^*y|^2
 &\ge \tfrac M2\,r_h^2\|z\|^2 |g^*y|^2\\
 &=\tfrac12 r_h^2\sum_q|\phi_q^*x|^2|g^*y|^2 .
 \end{aligned}
$$
Here (4) handles the choices $j_l$ even though they depend on $y$. If $Z$ were separable, add the inequalities over the summands. The second compression and Lemma 2 bound the left side by $Mh e^{-A_0m}s_W^{mM}$, whereas the first compression gives $\tfrac12 r_h^2 Mh s_W^{mM}$ on the right. But $e^{-A_0m}<\tfrac12 r_h^2$ for large $m$, since $h\le K^m$. This proves the extension principle.

## 5. The fifth link

Use the four-link map $U_4$ constructed [by reversing the cube](ppt-fourth.md), before adding flags. It has exactly the hypotheses (1). We detail the check because replacing those hypotheses by mere entanglement would be unjustified.

Use the notation of that paper's directional lemma. Its input basis is $d_{q,p}$, with no failure outcome, and the output target is $f=e_{\rm old}^{\otimes mh}$, where $e_{\rm old}$ is the target there. Use as $e$ any normalized coherent sum $\phi_q/\|\phi_q\|$. The first compression above, with $M=h$, gives positive expectation at $e\otimes f$, and $\phi_q$ is real in the specified basis. For each input coordinate $d_{q,p}$ take as pairs that coordinate and each element of a fixed orthonormal basis for $\ker U_4(P_{d_{q,p}})$. Also include a real orthonormal basis of the space of coherent sums $\sum_q\alpha_q\phi_q$ for $\alpha\in\ker C$, paired with each vector of a basis of the output. The first compression means these latter inputs have zero output. All are kernel pairs.

For any $y$ seen by $f$, the same slot contraction as in Section 4 gives one setting $j_l$ per slot for which $y$ is outside the range at every outcome. Indeed the directional exclusion property there is precisely what is needed for $y_l$. Hence every $d_{(l,j_l),p}$ belongs to the eligible span. So does $\phi_{(l,j_l)}$ for each $l$. The original code used $h$ bases with any $h$ vectors independent, so the corresponding $h$ rows of $U$ span $\mathbb C^h$. The coordinate vectors for these questions together with $\ker C$ therefore span the entire question space. The eligible inputs span all coherent sums, including $e$, as required.

Apply the extension principle to $U_4$. Tensor powers of the four PPT links are again four PPT links. The new encoder gives a fifth. Section 3 of [the cube paper](ppt-cube.md) converts them into a single channel whose fifth power has a nonseparable Choi matrix and whose sixth power is constant. The same two-map grouping and OpenAI Theorem 5.3 give the zero-key obstruction for its fifth-power Choi state. $\square$

The new nonseparability certificate controls a failure amplitude by a sum of many exact kernel tests. It does not by itself produce (1) for the five-link composite.

