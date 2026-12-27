# An eight-output Born gate with no central return power

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Hyperbolic uniqueness theorem](2026-12-26-noncentral.md#an-exact-uniqueness-decision-without-commutation) · [Exact checker](check_hyperbolic_noncentral.py)

Three mixed maps and a pure return on six integer counters force the two-coordinate Born law on all actual lists. Every positive power of the return fails to commute with each mixed map. No word containing a mixed letter equals a pure return power, even allowing inverse pure steps.

## The gate and its conserved form

Let $\alpha>1$ be the real root of $X^3-2X^2-1$, set $\beta=\alpha^{-1}$, and use $K=\mathbb Q(\alpha)$ and $\mathcal O=\mathbb Z[\alpha]$. The polynomial is irreducible by the rational root test. It has one real root since its values at both critical points are negative. Use either nonreal embedding $\tau$ of $K$. The identities
$$
  \alpha(\alpha^2-2\alpha)=1,\qquad
  \beta^3+2\beta=1,\qquad
  |\tau(\alpha)|^2=\beta,\qquad
  \tau(\alpha)+\overline{\tau(\alpha)}=2-\alpha=-\beta^2
$$
follow from the defining equation and the sum and product of the three roots.

On $\Lambda=\mathcal O^2$ use the [paired list gate](2026-12-26-external.md#the-part-of-the-law-forced-by-infinitely-many-mixed-outputs) with the matrices
$$
 U=\begin{pmatrix}\alpha^3&0\\0&\alpha^6\end{pmatrix},\qquad
 D_1=\begin{pmatrix}\alpha^3&\alpha^4\\\alpha^5&\alpha^5\end{pmatrix},\qquad
 D_2=\begin{pmatrix}\alpha^3&0\\\alpha^4&\alpha^3\end{pmatrix},\qquad
 D_3=\begin{pmatrix}0&1+\alpha^2\\\alpha^2&0\end{pmatrix}.
$$
The outputs are $D_j(x+y),D_j(x-y)$ for $j=1,2,3$ and $Ux,Uy$. All four maps are integral in the two copies of the power basis $1,\alpha,\alpha^2$. The return has moduli $\alpha^3,\alpha^6$ at the real place and $\beta^{3/2},\beta^3$ at each complex embedding, so it is hyperbolic.

For $z=\tau(\alpha)$ the off-diagonal entry in the sum of the three mixed Gram matrices is
$$
 \overline{z^3}z^4+|z^5|^2+\overline{z^4}z^3
   =\beta^3(z+\overline z+\beta^2)=0.
$$
The identity
$$
 |1+z^2|^2=1+\beta^2+\beta^4-2\beta
    =\beta^2+\beta^3+\beta^4
$$
uses $\beta^3+2\beta=1$. The two diagonal entries of the mixed Gram sum are therefore
$$
 \beta^2+2\beta^3+\beta^4+\beta^5=\beta,qquad
 \beta^2+2\beta^3+2\beta^4+\beta^5=\beta+\beta^4.
$$
Now $1=\beta^3+2\beta=\beta^6+2(\beta+\beta^4)$. It follows that
$$
 H(x)=|\tau(x_1)|^2+|\tau(x_2)|^2
   =H(Ux)+2\sum_{j=1}^3H(D_jx).
$$
By the parallelogram identity the full gate conserves the sum of $H$ over the operated positions. The normalized reading gives a law.

## The conserved ray and uniqueness

The rational algebra of the four operators is $M_2(K)$. Indeed, $\alpha^3$ and $\alpha^6$ each generate $K$: they cannot be rational since their real values exceed one and the moduli of their nonreal conjugates are less than one. Their minimal polynomials are distinct since their expanding real roots are distinct and each polynomial has exactly one expanding root. Polynomial evaluation at $U$ therefore gives every diagonal matrix over $K$, by the Chinese remainder theorem. Multiplying $D_1$ by the two coordinate projections on opposite sides gives nonzero multiples of both off-diagonal matrix units. Hence $K^2$ is the only nonzero invariant rational space.

Let $H'$ be any conserved positive semidefinite form. On the real-place summand, $H'\ge H'\circ U$ and $U^{-n}$ tends to zero. Thus for a vector $v$ in that summand, $0\le H'(v)\le H'(U^{-n}v)\to0$. Positivity puts the entire real summand in the kernel. On the nonreal summand, let $t$ be the largest value of $H'$ on the $H$-unit sphere. Then $tH-H'$ is a conserved positive semidefinite form with a nonzero kernel on that summand. Its kernel is stable under all four operators, since every contribution to its conserved equation is nonnegative. The real span of the action of $M_2(K)$ on the nonreal summand is $M_2(\mathbb C)$, so the kernel there is the full summand. This proves $H'=tH$.

Both $U$ and $D_2$ are unimodular. In particular $D_2^{-1}$ is integral and belongs to $A=\mathbb Z[U,D_1,D_2,D_3]$ by Cayley–Hamilton. For every $x$ the inverse step $D_2^{-1}x$ belongs to $Ax$. The [hyperbolic uniqueness theorem](2026-12-26-noncentral.md#an-exact-uniqueness-decision-without-commutation) applies with this single invertible mixed map and the conserved ray above. For every nonzero list $L$ the unique law assigns each occurrence $x$ probability $H(x)/\sum_{y\in L}H(y)$.

## Return powers and mixed words

At the real place the two diagonal entries of $U^n$ are distinct for every $n\ne0$. Each $D_j$ has a nonzero off-diagonal entry, so $U^n D_j\ne D_j U^n$ for each $j$. A positive return power cannot even conjugate the mixed family to itself, since iterating a finite permutation would give a power commuting with every mixed map.

The determinants over $K$ of $D_1,D_2,D_3$ are $\alpha^8(1-\alpha),\alpha^6,-\alpha^2(1+\alpha^2)$, respectively. Their absolute integral determinants are $2,1,2$. For the first one, $N(1-\alpha)=-2$ by evaluation of the cubic at one. For the third, $N(1+\alpha^2)=2$ by evaluating the cubic at $i$ and $-i$ and multiplying. A word containing $D_1$ or $D_3$ therefore has even determinant. A word using $D_2$ as its only mixed letter is lower triangular at the real place with positive diagonal entries and a strictly positive lower-left entry. To see this, multiplication of two such nonnegative triangular matrices with positive diagonal entries retains a positive lower-left entry from either factor. This applies to any intervening $U^a$, $a\in\mathbb Z$. In either case the word cannot equal any pure return power.
