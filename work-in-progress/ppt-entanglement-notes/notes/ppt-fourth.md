# A PPT channel with entangled fourth power

December 13, 2026. This result uses the constructions and notation of [A PPT channel whose cube preserves entanglement](ppt-cube.md). The upstream arithmetic example is the same.

## Theorem

In some finite dimension there is a PPT channel $\Theta$ whose fourth iterate is not entanglement breaking. It may be chosen so that its fifth iterate is constant. The normalized Choi state of its fourth power has zero distillable key with the uniform $1/5$ trace-norm obstruction of OpenAI Theorem 5.3 in the stated protocol model.

The issue in increasing the length is that product vectors in the range of a Choi matrix preclude complete steering by any finite tensor power. We relax the required targets to directions seen by a single functional. We will use the new measurement at the other end of the chain.

## 1. A directional extension

Let $T:\mathcal L(A)\to\mathcal L(B)$ be CP and $e\in B$ satisfy $e^*T(I)e>0$. Suppose a finite family of unit pairs $(a_i,b_i)$ satisfies
$$
 T(P_{a_i}) b_i=0,\qquad
 \operatorname{span}\{a_i:b_i^*b\ne0\}=A
 \quad\text{whenever }e^*b\ne0. \tag{1}
$$

**Lemma.** For some positive integers $m,h$ and a PPT map $G$ into $\mathcal L(A^{\otimes mh})$, the Choi matrix of $T^{\otimes mh}\circ G$ is nonseparable.

**Proof.** Theorem B of the companion proof gives the same adaptive POVMs for all $b\in B^{\otimes m}$ with $(e^{\otimes m})^*b\ne0$, with one change in the eligibility rule. At a node with $d$ slots left and remaining tensor $v$, use the eligible set
$$
 \left\{i:\left(b_i^*\otimes(e^{\otimes(d-1)})^*\right)v\ne0\right\}.
$$
It spans on the input side by (1), since the contraction of $v$ on its final $d-1$ slots against $e$ gives a vector seen by $e^*$. After contracting the first slot by $b_i^*$ this same hypothesis is preserved. The uniform estimate, Neumann series and kernel proof of Theorem B apply unchanged. In particular, for every choice of outcomes in the resulting $h$ POVMs,
$$
 \bigcap_j \operatorname{ran}T^{\otimes m}(D_{j,a_j})
 \ \subseteq\ (e^{\otimes m})^\perp. \tag{2}
$$

Now apply the construction (7)–(9) of Theorem C to $S=T^{\otimes m}$ and these measurements. For every product vector $x\otimes b$ in the resulting Choi range, either $x$ is orthogonal to every $\phi_q$, or (10) there and (2) put $b$ in the subspace orthogonal to $e^{\otimes m}$ on at least one slot. Thus
$$
 \langle\phi_q\otimes e^{\otimes mh},x\otimes b\rangle=0
 \qquad\text{for every }q.
$$
But (9) gives the strictly positive expectation $(e^*T(I)e)^{mh}$ at this same test vector. This contradicts separability. $\square$

## 2. Reversing the cube

Let $U=S^{\otimes h}\circ G$ be the three-link map constructed in the companion theorem, with input space $C$ indexed by $(q,a)$, $q=(l,j)$, and output $B^{\otimes h}$. In this section $S$ and $h$ refer to that first construction, where the common range intersection is zero. Put
$$
 R=U^\sharp,\qquad U^\sharp(X)=\sum_\nu K_\nu^{\mathsf t} X\overline{K_\nu}
$$
if $K_\nu$ are Kraus matrices for $U$. This transposes every Kraus matrix and swaps the Choi factors. It reverses the order of compositions and preserves the PPT property by the swap identity. Thus $R$ is a composition of three PPT maps.

Fix any question $q_0$ and let $e=\phi_{q_0}\in C$. The expectation $e^*R(I)e=\operatorname{Tr}(S(I)^{\otimes h})$ is positive by (9). We claim that $R,e$ satisfy (1).

For a coordinate $i=(q,a)$ let $f_i$ be its basis vector. Set
$$
 B_i=\operatorname{ran}U(P_{f_i})=
 \operatorname{ran}S(I)^{\otimes(l-1)}
 \otimes\operatorname{ran}S(D_{ja})
 \otimes\operatorname{ran}S(I)^{\otimes(h-l)} .
$$
For each member $y$ of an orthonormal basis of $B_i^\perp$, use the pair $(\bar y,f_i)$ in (1). Indeed $f_i\otimes y$ belongs to $\ker J(U)$, so $R(P_{\bar y})f_i=0$ by the swap and Choi identities.

One more family of pairs handles coherent sums outside the code. With $U_0$ the real matrix of rows $u_q^{\mathsf t}$ in Theorem C, let $W$ be the space of vectors $\sum_q\alpha_q\phi_q$ for $\alpha\in\ker U_0^*$. By (9) we have $W\otimes B^{\otimes h}\subseteq\ker J(U)$. Add all pairs $(\bar y,w)$ from fixed orthonormal bases of $B^{\otimes h}$ and $W$.

Now take $x\in C$ with $e^*x\ne0$. If $x$ is not orthogonal to $W$, the second family already supplies a spanning set on the input of $R$. Otherwise $s=(\phi_q^*x)_q$ belongs to $\operatorname{ran} U_0$, and is nonzero because $e^*x\ne0$. By (7) in the companion there is some $l$ for which every $s_{lj}\ne0$. For each $j$ select $i_j=((l,j),a_j)$ with $f_{i_j}^*x\ne0$. The intersection of the spaces $B_{i_j}$ is zero by the original Theorem B. Hence the spaces $\overline{B_{i_j}^\perp}$ span the whole input of $R$. The first family therefore supplies the required span in (1). This proves the claim.

Applying the lemma to $R$ gives the four PPT maps. The block construction in Section 3 of the companion proof turns them into a single channel, which sends every input to the absorbing flag after five steps. The same two-map grouping of its fourth power yields the stated key obstruction. $\square$

## 3. Limitation of this step

For the fourth iterate construction the product obstruction concerns a pair of proper local subspaces. Every range product vanishes against their tensor product. This need not imply the one-sided spanning hypothesis (1) on either side. Thus one cannot simply repeat the directional lemma by alternately reversing the chain.

