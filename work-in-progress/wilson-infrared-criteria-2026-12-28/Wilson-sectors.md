# Rare momentum sectors on the physical Wilson family

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the derivations and checks. We combine the [moving tile and contact bounds](Wilson-contacts.md#1-a-bound-valid-at-all-separations) with transfer estimates at the **original period**. This gives a conditional bound on every energy window, even after selecting a thermal subset of exponentially small probability. A second, nonlinear estimate transports a momentum-sector probability across a whole interval of spatial plaquette couplings.

## 1. The price of conditioning

Use [the actual homogeneous family and literal templates](Wilson-response.md#1-the-uniform-estimate). Let $K$ be the symmetric positive transfer, $Z=\operatorname{Tr}K^M$, $\pi_i=\lambda_i^M/Z$, $L=Ma$, with $a=a_N$ and $\lambda_i>0$ on the counted spectrum. Energies are relative to the Perron eigenvalue. Write $H$ for a real sum of centered spatial templates on one slice, with coefficient $\ell^1$ norm $F$. The templates are bounded gauge-invariant polynomials from a fixed finite list of fixed stencils. All $D_N$ below are subpower in $a^{-1}$, uniform in the period index, with enlargement allowed. Use physical units fixed by the construction.

**Theorem 1.** Take any projection $Q$ commuting with $K$ and use a joint eigenbasis. Write $P=\operatorname{Tr}(QK^M)/Z>0$ and $\gamma=L^{-1}\log(1/P)$. For every $v\ge0$,
$$
 \left(\frac1P\sum_{i\in Q,\ j:\ E_j-E_i\le v}
                 \pi_i |H_{ij}|^2\right)^{1/2}
          \le D_N F\,a^4(1+v+\gamma)^4 .                         \tag{1}
$$
The notation $i\in Q$ means $Qe_i=e_i$. Null eigenvalues are excluded. In particular the cost of a sector of probability $\exp(-bL)$ is polynomial in $b$, uniformly in the box size. The bound allows regulator-dependent $Q$ and $v$. A fixed number of separated moments would instead lose a power of $1/P$ in this argument.

*Proof.* Choose a schedule tile side $d=r_m$ as in [Wilson contacts (1)–(2)](Wilson-contacts.md#1-a-bound-valid-at-all-separations). The number $n=M/d$ is even. Put
$$
                   B=K^{d/2}H K^{d/2}.
$$
At every such scale with sufficiently large $d$,
$$
                    Z^{-1/n}\|B\|_n\le D_N F d^{-4}.              \tag{2}
$$
Indeed for **one** stencil the $n$th power of the normalized Schatten norm is the expectation of its $n$ centered copies at equal time spacings $d$ on the actual torus. Translate the common grid to put their common spatial anchor and each time anchor at tile centers. There is just one insertion per occupied tile. The occupied tile inequality bounds the absolute expectation by the product of the $n$ moving tile roots, each at most $D_N d^{-4}$. This is a direct use of the root estimate with arbitrary occupancy. No constant for a list of $n$ distinct templates is needed. Now sum by the Schatten triangle inequality, so unrelated spatial centers never need a common good offset.

The exact window sum before division by $P$ is at most
$$
  e^{adv} Z^{-1}\operatorname{Tr}(QK^{M-2d}B^2)
   \le e^{adv} P^{1-2/n}\left(Z^{-1/n}\|B\|_n\right)^2 .         \tag{3}
$$
The first bound inserts $(\lambda_j/\lambda_i)^d$ and uses positivity term by term. The second is Schatten Hölder with indices $n/(n-2),n/2$, with the operator norm at $n=2$. Thus the square-root loss after conditioning is at most $\exp(ad(v/2+\gamma))$.

Choose the largest allowed schedule side at most
$c/[a(1+v+\gamma)]$ for fixed $0<c\le\min(1,a_{m_0})$. By the subpower maximum ratio between successive schedule sides, the rounding costs a subpower in $d^{-4}$. If no such side is large enough to contain the stencils with margin, the same ratio bound gives $1\le D_N a^4(1+v+\gamma)^4$. Use the direct row bound $\|H\|\le C F$ in that case. This proves (1). $\square$

For a whole spatial layer $F=O((L/a)^3)$, the right side is $D_N L^3 a(1+v+\gamma)^4$. In particular (1) replaces the exponential cost of a growing energy window in [Wilson response (7)](Wilson-response.md#5-energy-windows-and-the-remaining-loss) by a fourth power. At fixed $L$ and bounded $\gamma$ it vanishes through $v=a^{-\alpha}$ for every $\alpha<1/4$.

**A tail bound for the pinched score.** Diagonalize the compression of $H$ within each positive eigenspace of $K$ and denote the resulting entries by $h_i$. For $t>0$ and $F>0$,
$$
 \sum_{|h_i|\ge t}\pi_i
 \le \exp\left[-L\left(\left(\frac{t}{D_N F a^4}\right)^{1/4}-1\right)_+\right].
$$
Choose $Q$ to be the indicated subset in (1) with $v=0$ and retain only diagonal terms. This is an actual thermal estimate, independent of whether any gap is present.

## 2. A finite change of coupling in a sector

Take a translation-invariant centered spatial score $H$ with $V$ terms as in [the contact theorem (4)–(5)](Wilson-contacts.md#2-nested-reflection-and-exponential-moments), including the bounded multiplicity condition. For instance take the complete spatial plaquette layer. Take $Q$ to project onto any set of spatial momenta, including a set of axial momentum numbers. Then $Q$ commutes with $H,K$. With $z$ real define
$$
 K_z=K^{1/2}e^{zH}K^{1/2},\qquad
 R_Q(z)=Z^{-1}\operatorname{Tr}(Q K^{M-m}K_z^m),
 \qquad P_z=R_Q(z)/R_1(z).
$$
This changes the score coefficient on $m$ consecutive slices, $1\le m\le M$. A scalar from centering cancels. These are precisely the sector weights from Fourier inversion of the shifted time seam in the modified box. Positivity follows by resolving the trace into two positive factors in the sector. Put
$$
       C_N(z)=D_N\min\{ V(z^2+a^4|z|),\ (V+M a^8V^2)z^2\},
             \qquad \rho=m/M .
$$

**Theorem 2.** For every $P>0$ one has
$$
 P^{1+\rho}e^{-2m C_N(z)}\ \le\ P_z\ \le\
 P^{1-\rho}e^{m C_N(z)} .                                       \tag{4}
$$
In addition the lower bound can be replaced by
$$
 P_z\ \ge\ P\exp[-m C_N(z)-m|z|D_N V a^4(1+\gamma)^4].          \tag{5}
$$
At zero coupling change,
$$
              |(\log P_z)'_{z=0}|\le m D_N V a^4(1+\gamma)^4 .   \tag{6}
$$

*Proof.* Changing **all** slices gives the ordinary homogeneous exponential moment of the sum of the $M$ scores in the original law. By the contact theorem it is at most $\exp(M C_N(z))$.

The second term defining $C_N$ includes the full $M$ from applying the quadratic estimate to $MV$ terms. Hölder in the sector gives
$$
 R_Q(z)\le P^{1-\rho}
       \left(Z^{-1}\operatorname{Tr}K_z^M\right)^\rho
                  \le P^{1-\rho} e^{mC_N(z)} .                  \tag{7}
$$
At $m=M$ just discard the sector projection. For the denominator $1\le R_1(z)\le e^{mC_N(z)}$ by Jensen in the original law and (7).

For the reverse bound use the eigenbasis of $K$ in the sector. Scalar spectral Jensen and Cauchy–Schwarz give
$$
 \langle i|K_z^m|i\rangle\ge
     \lambda_i^m\langle i|e^{zH}|i\rangle^m,\qquad
 \langle i|e^{zH}|i\rangle\langle i|e^{-zH}|i\rangle\ge1 .
$$
Therefore $R_Q(z)R_Q(-z)\ge P^2$ by weighted Cauchy–Schwarz. Use (7) at $-z$ and the upper denominator bound to get (4). Alternatively Jensen once more yields
$$
   R_Q(z)\ge P\exp\left(m z\sum_{i\in Q}\pi_i H_{ii}/P\right).
$$
The conditional mean is bounded by (1) and Cauchy–Schwarz. This gives (5). Differentiation at zero gives the same conditional mean times $m$, since the unconditioned score is centered. This proves (6). $\square$

### Transfer of an exponential rate

For $I_z=-L^{-1}\log P_z$, equation (4) gives
$$
             |I_z-I_0|\le \rho I_0 +2mC_N(z)/L .                 \tag{8}
$$
Consequently bounded rates agree up to $o(1)$ in either direction whenever $\rho=o(1)$ and $m C_N(z)=o(L)$. This conclusion is simultaneous in the choice of momentum set, including sets selected after the change of coupling. The first term of $C_N$ often suffices. For a full layer $V=O((L/a)^3)$ and $m a=o(1)$, at fixed $L$ the choice
$$
                  |z|\le a^{3/2+\epsilon}/\sqrt m
$$
makes $m C_N(z)=o(1)$ for any fixed $\epsilon>0$. In the mesh-first limits one can even multiply this width by any fixed finite function of $L$. These comparisons concern changes of finitely many or thin consecutive layers. The estimates also hold at $m=M$, where (8) alone no longer transfers a rate.

For example, to apply [the prescribed shift criterion](Wilson-matching.md#6-one-fourier-mode-of-one-seam-distribution), suppose $\rho=o(1)$ and $m C_N(z)=O(1)$. If in the altered box $P_z(S^c)=o(1)$ and $P_z(S+d)\le\exp(-bL+o(L))$, (4) gives $P(S^c)=o(1)$ and the same exponential upper rate for $P(S+d)$. For $b>|\kappa|>0$ and $2\pi d/L\to\kappa$ this implies gap at least $\sqrt{b^2-\kappa^2}$ under the reconstruction hypotheses there. For $m C_N(z)=o(L)$ the same conclusion holds if the omitted mass also has a strictly positive decay rate.

**What is still missing.** These unconditional Wilson estimates bound the response of a rare sector and transfer an upper estimate if one is known. Neither provides the first exponentially small translated weight. At full removal of a spatial layer the contact term in (8) is too large. The same-slice scalar cancellation in [Wilson contacts §3](Wilson-contacts.md#3-consequence-for-a-restoration-interval) remains relevant here. Neither a modified-period construction nor uniform analyticity in the bare coupling has been assumed.
