# A PPT channel whose cube preserves entanglement

Research manuscript, December 13, 2026.

## Result and inputs

**Theorem A.** In a finite dimension there is a completely positive trace-preserving map $\Theta$ such that its output transpose is completely positive and $\Theta^3$ is not entanglement breaking. There are also three rectangular PPT maps whose composite has a nonseparable Choi matrix. The normalized Choi matrix of this composite has zero distillable secret key in the protocol model below.

We use the [OpenAI September 27 paper, *Entanglement with zero distillable secret key in local dimension ten*](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Entanglement-with-zero-distillable-secret-key-in-local-dimension-ten-September-27-2026/paper.pdf) as a mathematical input. The specific data needed for the channel theorem are two PPT maps $F_1,F_2:M_{10}\to M_{10}$ and twenty unit pairs $(a_i,b_i)$ in dimension ten with

$$
 T=F_2\circ F_1\ne0,\qquad T(a_i a_i^*) b_i=0,
 \qquad\text{every ten }a_i\text{ and every ten }b_i\text{ independent}. \tag{1}
$$

These are the maps (6.5) and normalized quadratic vectors of Proposition 6.1 and Lemma 7.1 of that paper. In its notation one takes $a_i$ proportional to $\overline{\widehat{x_i}}$ and $b_i$ proportional to $\widehat{x_i}$, by (6.6) and the input transpose in the Choi convention. We need the exhibited kernel products, beyond the bare assertion of product-free range in Theorem 1.2. We also use the paper's Theorem 5.3 for the key consequence. We explain exactly which parts of our construction use these inputs.

The passage from two to three maps has two steps.

1. Product vectors in the kernel give measurements on a finite tensor power whose conditional state supports admit no common hidden direction. This gives a separate steering theorem for the dimension-ten state.
2. A family of such measurements can be encoded by **one** PPT map. The test for nonseparability uses coherent sums over the different outcomes of each measurement. An elementary family of real orthonormal bases forces one complete family of measurements to survive any product decomposition.

The dimensions delivered here can be enormous. In particular, the theorem concerns a finite number of compositions with unrestricted dimension. It says nothing about entanglement surviving indefinitely in any one dimension.

## Conventions

Write $\mathcal L(A)$ for complex matrices on the finite-dimensional Hilbert space $A$, $P_v=vv^*$ for a unit vector and $\operatorname{ran}$ for the range. A map $T:\mathcal L(A)\to\mathcal L(B)$ is PPT when both $T$ and $\mathsf t\circ T$ are completely positive (CP), with $\mathsf t$ the ordinary transpose in a fixed orthonormal basis. Our Choi matrix is

$$
 J(T)=\sum_{i,j}|i\rangle\langle j|\otimes T(|i\rangle\langle j|).
$$

Thus $\operatorname{Tr}_A[(X^{\mathsf t}\otimes I)J(T)]=T(X)$. PPT maps are closed under tensor product and composition. Pre- or post-composing with a CP map preserves PPT, since conjugating a CP map by input and output transpose conjugates each Kraus matrix entrywise. A separable positive matrix is a finite sum of projectors onto unnormalized product vectors. Each summand lies in the range of the matrix, by testing its kernel.

## 1. A criterion for steering with no hidden-state component

A finite family of POVMs $(D_{qa})_a$ on $A$, indexed by settings $q=1,\ldots,h$, **excludes every direction for $T$** if

$$
 \bigcap_{q=1}^h\operatorname{ran} T(D_{q,a_q})=\{0\}
 \quad\text{for every choice of one outcome }a_q\text{ per setting}. \tag{2}
$$

Here $D_{qa}\ge0$ and $\sum_a D_{qa}=I$. Equivalently, for every nonzero $b\in B$ there is a setting for which all conditional output ranges miss $b$. Missing a direction means that $b$ is outside the range. It need not be orthogonal to that range.

On $J(T)/\operatorname{Tr}J(T)$ measure $D_{qa}^{\mathsf t}$ on the first system. This produces the subnormalized states $T(D_{qa})/\operatorname{Tr}J(T)$ on the second. Their sum is independent of $q$. A local hidden-state component would be a nonzero collection of positive matrices $\sigma_\lambda$ on the second system, indexed by deterministic choices $\lambda=(a_q)_q$, with
$\sum_{\lambda:\lambda(q)=a}\sigma_\lambda\le T(D_{qa})/\operatorname{Tr}J(T)$ for every $q,a$. One may refine stochastic responses to deterministic ones by independently drawing all putative outcomes, conditional on the hidden state. Such a component exists exactly when (2) fails. Indeed any nonzero $\sigma_\lambda$ supplies a common direction. Conversely any unit vector in the intersection supplies a sufficiently small positive multiple of its projector dominated by all the finitely many selected states, by restricting their inverses to their ranges. Thus (2) gives steerable weight one, in a finite experiment with full state tomography at the trusted party.

**Theorem B.** Let $T\ne0$ be CP and suppose a finite collection of unit pairs $(a_i,b_i)\in A\times B$ satisfies
$$
 T(P_{a_i})b_i=0,\qquad
 \operatorname{span}\{a_i:b_i^*b\ne0\}=A
 \quad (0\ne b\in B). \tag{3}
$$
Then for some finite $m$, a finite family of POVMs excludes every direction for $T^{\otimes m}$. Conversely, if $J(T)$ has a nonzero product vector in its range, no tensor power has such a family.

Condition (1) implies (3), since at most nine of the twenty $b_i$ can be orthogonal to a nonzero $b$.

**Proof.** Set $Q_i=I-P_{a_i}$ and let $N$ be the number of pairs. For any nonempty index set $G$ whose $a_i$ span $A$ we have
$$
 \frac1{|G|}\sum_{i\in G}Q_i\le (1-\delta) I
$$
for a common $\delta>0$. Indeed the complementary average is positive definite, and the number of sets is finite. Take $m$ so that $\epsilon=(1-\delta)^m<1/6$.

For any unit vector $b\in B^{\otimes m}$ draw a word $w=(i_1,\ldots,i_m)$ adaptively. Starting with $b$, at each step contract the first remaining tensor factor with $b_i^*$, choosing $i$ uniformly among those giving a nonzero remaining vector. These eligible $a_i$ span $A$. To see this, contract the other remaining factors against any functional leaving a nonzero first-factor vector, and apply (3) to that vector. Our rule therefore never stops prematurely. At the end
$$
 b_w^*b\ne0,\qquad b_w=b_{i_1}\otimes\cdots\otimes b_{i_m}.
$$

Put $Q_w=Q_{i_1}\otimes\cdots\otimes Q_{i_m}$ and $P_w=I-Q_w$. Conditioning on every prefix and averaging out the last coordinate gives
$$
 0\le\mathbb E Q_w\le \epsilon I, \tag{4}
$$
by repeating the uniform bound on the eligible sets backwards. No independence of the letters is asserted.

The range of $P_w$ is the sum of the subspaces where at least one designated slot $j$ is in $\mathbb C a_{i_j}$. For any positive matrix $D$ supported there,
$$
 T^{\otimes m}(D)b_w=0. \tag{5}
$$
In fact, if $K_\nu$ are Kraus matrices for $T$, (3) gives $b_{i_j}^*K_\nu a_{i_j}=0$ for every $\nu$. Each row $b_w^*(K_{\nu_1}\otimes\cdots\otimes K_{\nu_m})$ therefore vanishes on the whole sum of subspaces, including coherent superpositions across different slots.

It remains to make the supported matrices sum to the identity **exactly**. On Hermitian matrices with the operator norm put
$$
 \mathcal E(X)=\mathbb E[P_w X P_w].
$$
Expansion at $P_w=I-Q_w$ gives $\|\mathcal E-\mathrm{id}\|\le 3\epsilon$, since
$-\|X\|\mathbb E Q_w\le\mathbb E[Q_w X Q_w]\le\|X\|\mathbb E Q_w$.
The Neumann series yields $X=\mathcal E^{-1}(I)$ Hermitian with
$\|X-I\|\le3\epsilon/(1-3\epsilon)<1$. Hence $X$ is positive definite and
$$
 D_w=\Pr(w)\,P_w X P_w
$$
is a POVM over the words drawn with positive probability. By (5) every outcome misses $b$. There are only finitely many possible probability trees, since all choices are uniform on subsets of a fixed alphabet and the depth is $m$. Thus finitely many POVMs suffice simultaneously for all $b$. For a construction without choosing representatives $b$, include all trees of depth $m$ with every node uniform on a subset whose $a_i$ span $A$. Inequality (4) and the POVM normalization hold for every such tree.

For the converse, if $u\otimes v$ is a unit product in the Choi range, $J(T)\ge c P_u\otimes P_v$ for some $c>0$. The analogous inequality for tensor powers gives, in every POVM on the first party, an outcome whose conditional state dominates a positive multiple of $P_{v^{\otimes m}}$, as some outcome has positive expectation at $u^{\otimes m}$. This prevents (2). $\square$

**Consequence.** The state of OpenAI Theorem 1.1 has zero distillable key, yet a finite number of copies gives steerable weight one, in either direction. For reverse steering, swap the kernel factors and conjugate the input vector as prescribed by the Choi convention. Both twenty-point sets retain the independence property. No communication or postselection is required for the steering measurements.


## 2. Encoding the incompatible choices in a PPT map

**Theorem C.** Suppose $S:\mathcal L(A)\to\mathcal L(B)$ is CP, nonzero, and admits a family of $h$ POVMs satisfying (2). There is a PPT map $G$ into $\mathcal L(A^{\otimes h})$ such that
$$
 J(S^{\otimes h}\circ G)\quad\text{is nonseparable}. \tag{6}
$$
In fact there is a projection of the input space on which every product vector in this Choi range vanishes, but on which the Choi matrix has positive mass.

**Proof.** We can first arrange projective measurements $P_{ja}$ for the $h$ settings $j$ on one larger space $A'$ and a common isometry $V:A\to A'$ such that $V^*P_{ja}V=D_{ja}$. For example, pad outcomes to a common number $r$, embed by $Vx=x\otimes e_1$ and extend the map $Vx\mapsto\sum_a D_{ja}^{1/2}x\otimes e_a$ to a unitary for each $j$. Pull the coordinate projections back by these unitaries. Replace $S$ temporarily by $S'(X)=S(V^* X V)$. This preserves (2), and the compression can be absorbed in $G$ at the end.

Choose $h$ real orthonormal bases $(u_{lj})_{j=1}^h$ of $\mathbb R^h$, indexed by $l=1,\ldots,h$, such that any $h$ vectors in the union are independent. Independent Haar bases work with probability one. For any fixed selection of $h$ vectors, reveal the selected columns one basis at a time. Within a basis they are uniform orthonormal frames. Conditional on independence of the previously revealed vectors, their span omits a direction orthogonal to the already selected columns of the current basis. The next random column avoids that span almost surely. There are finitely many selections. In particular, for every $0\ne z\in\mathbb C^h$ there is some $l$ with
$$
 u_{lj}^{\mathsf t} z\ne0\qquad (j=1,\ldots,h). \tag{7}
$$
Otherwise one zero per basis gives $h$ independent real vectors annihilating $z$.

A question $q=(l,j)$ asks to perform measurement $j$ in slot $l$ of $(A')^{\otimes h}$. Let $R_{qa}$ be the corresponding projection, identity on all other slots. Let $u_q=u_{lj}$ and $c_{qr}=u_q^{\mathsf t}u_r$. For $c_{qr}\ne0$ the projections of questions $q,r$ commute. Indeed different slots commute, and different questions within one slot have orthogonal vectors. On matrix units indexed by question-outcome pairs define
$$
 G'(|q,a\rangle\langle r,d|)=c_{qr}R_{qa}R_{rd}. \tag{8}
$$
This is the projection construction of OpenAI Proposition 9.1 with a different choice of settings and a different nonseparability test. For completeness, its Choi matrix is the operator Gram matrix of the maps $\xi\mapsto u_q\otimes R_{qa}\xi$. It is invariant under transposing the input factor by the commutation just proved, so its output partial transpose is its full transpose and is positive. Thus $G'$ is PPT. Set
$$
 G(X)=(V^*)^{\otimes h}G'(X)V^{\otimes h},\qquad
 Z=J(S^{\otimes h}\circ G)=J((S')^{\otimes h}\circ G').
$$

The key constraint concerns the unnormalized vectors $\phi_q=\sum_a|q,a\rangle$. Equation (8) gives
$$
 (\langle\phi_q|\otimes I)Z(|\phi_r\rangle\otimes I)
   =c_{qr}\, S(I)^{\otimes h}. \tag{9}
$$
The diagonal is nonzero. Let $U$ have rows $u_q^{\mathsf t}$ so $C=(c_{qr})=UU^*$. If $\alpha\in\ker C$, positivity and (9) show that $(\sum_q\alpha_q\phi_q)\otimes b$ lies in the kernel of $Z$ for every $b$.

Suppose $x\otimes b\ne0$ is in the range of $Z$. Then $s=(\langle\phi_q,x\rangle)_q$ belongs to $\operatorname{ran} U$. If it is nonzero, (7) provides $l$ for which all $s_{lj}$ are nonzero. Hence for every $j$ we can choose $a_j$ with $x_{(l,j),a_j}\ne0$. Compressing $Z$ to this single coordinate on its first system shows that
$$
 b\in B^{\otimes(l-1)}\otimes\operatorname{ran} S(D_{j,a_j})\otimes B^{\otimes(h-l)}
 \qquad \text{for every }j. \tag{10}
$$
Indeed the compressed matrix has $S(D_{j,a_j})$ at slot $l$ and $S(I)$ elsewhere. Its range contains $b$ since $Z$ dominates a positive multiple of the projector onto $x\otimes b$. By (2), (10) forces $b=0$, as is seen by contracting every other factor with arbitrary functionals.

Therefore every product vector in $\operatorname{ran} Z$ has $s=0$. In a separable decomposition this would force the entire left side of (9) to be zero. This contradicts its nonzero diagonal and proves (6). The projection in the theorem is onto the span of the $\phi_q$. $\square$

## 3. Three links and one iterated channel

Take $T$ from (1), $m$ from Theorem B, $S=T^{\otimes m}$ and $h,G$ from Theorem C. The three maps
$$
 L_1=G,\qquad L_2=F_1^{\otimes mh},\qquad L_3=F_2^{\otimes mh}
$$
are PPT. Their composite has the nonseparable Choi matrix $Z$ just exhibited.

For clarity, the following construction turns any sequence of $k$ nonzero rectangular PPT maps $L_i:\mathcal L(H_{i-1})\to\mathcal L(H_i)$ into a single channel. Work on the orthogonal direct sum $H_0\oplus\cdots\oplus H_k\oplus\mathbb C f$, using block coordinate embeddings and the projection $P_f$ onto the last summand. Choose $c_i>0$ small enough that $E_i=I-c_i L_i^\dagger(I)\ge0$, where the dagger denotes Hilbert–Schmidt adjoint. Measure the block index, discarding coherences. On input $X_{i-1,i-1}$ send $c_i L_i(X_{i-1,i-1})$ to block $i$ and $\operatorname{Tr}(E_i X_{i-1,i-1})P_f$ to the last block. Send all mass from $H_k$ and $\mathbb C f$ to the last block.

The resulting map $\Theta$ is trace preserving. Its summands are PPT, since the coordinate compressions and embeddings are CP and the flag terms are measure-and-prepare. The compression of $\Theta^k$ from $H_0$ to $H_k$ is exactly $(\prod_i c_i)L_k\circ\cdots\circ L_1$. If the Choi matrix of $\Theta^k$ were separable, its local compression to these two blocks would be separable as well. Applying this with $k=3$ proves the channel claim. The construction also gives an entanglement-breaking fourth power in this example, since every branch then lands in the flag.

Finally the Choi state of a nonzero composition $M\circ L$ of two PPT maps belongs to OpenAI's class $\mathcal C$. Indeed, write $L(X)=\sum_\nu K_\nu X K_\nu^*$, let $L^\sharp$ have Kraus matrices $K_\nu^{\mathsf t}$ and let $\Omega=\sum_j e_j\otimes e_j$ on two copies of the intermediate space. Then
$$
 J(M\circ L)=(L^\sharp\otimes M)(\Omega\Omega^*).
$$
The swap of the two Choi factors sends $J(L)$ to $J(L^\sharp)$, so $L^\sharp$ is PPT. The vector $\Omega$ can absorb normalization. Take $L=L_1$, $M=L_3\circ L_2$, or take $L=\Theta$, $M=\Theta^2$. OpenAI Theorem 5.3 thus gives the unhalved trace-norm gap of at least $1/5$ from an ideal secret bit for every finite tensor power in its local-instrument protocol model, allowing joint processing of the copies, two-way public discussion, Eve holding a purification and the public record, and no other shared private resource. This proves the key assertion of Theorem A.

## 4. What would be needed for longer chains?

The argument gives a general increment of one in length when a sequence of PPT maps has a composite satisfying (3). The output obstruction in Theorem C is weaker. Its proof places every range product in a proper subspace on the first factor. It does not exclude products there. Any such product prevents direct reapplication of Theorem B. In particular, replacing the condition of Theorem B by mere entanglement would be invalid. No bound independent of dimension on the necessary number of links follows in either direction.

