# All the integral directions of a three-output gate occur

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [The fixed-order cubic](dual-cubic.md#from-six-coefficients-to-three-integers) · [The probability criterion](2026-12-26-three-test.md#classification-of-individual-gates) · [Exact checks](check_dual_cubic.py)

## Realization theorem

Take any primitive $p\in\mathbf Z^2$ and primitive $w\in\mathbf Z^3$ with
$$
               p_1p_2\ne0,\qquad p^tp=w^tw=N.
$$
These are all the restrictions on the rational direction $Rp=w$ of a forcing three-output gate as the mixed cubic order varies.

**Theorem 1.** Prescribe in addition any finite set $S$ of rational primes. For $\gg_{p,w,S} X^{1/3}$ pairwise nonisomorphic mixed cubic fields of absolute discriminant at most $X$, there is a forcing gate $R$ with $Rp=w$ whose entries generate the full ring of integers. One can take the discriminant squarefree and every prime of $S$ inert. In particular these maximal orders all have minimum three. The theorem holds for the scalar experiment and the coordinate-root experiment.

Necessity follows from [recovery from a gate](2026-12-26-three-orders.md#recovering-the-order-and-generator-from-a-gate). A signed permutation of outputs preserves the forcing criterion. When $w$ is obtained by appending zero to $p$ and applying such a permutation we use the [power-basis family](2026-12-26-three-orders.md#an-infinite-family-at-every-primitive-slope) directly. We give the construction for all other pairs first.

## Start from the two prescribed vectors

Choose $r\in\mathbf Z^2$ with $\det(p,r)=1$ and write $A=p^tr$, $T=r^tr$, so $NT-A^2=1$ and $A\ne0$. Choose an integral column $Z_0$ with $w^t Z_0=A$ and take a basis $Z_1,Z_2$ of the integral plane perpendicular to $w$. Write $Z$ for these three columns and $e=(1,0,0)^t$. Set
$$
                    H=Z^t Z-Tee^t,\qquad C=H^{-1}.
$$
Then $|\det Z|=|A|$ by primitivity. Factoring $H=Z^t(I-Tww^t/A^2)Z$ gives determinant $-1$ and signature $(2,1)$. Also $C(e,e)=-N$ by the complementary minor. It suffices up to the support condition to turn this marked unimodular form into $C(x,y)=\operatorname{Tr}(gxy)$ on a mixed cubic order with $e=1$. Indeed $g$ will have positive real sign by the signature and generate the codifferent. Take $z=Zu$ where $u$ is the ordered basis column, and use $R=(w,z)(p,r)^{-1}$. This is exactly the [rank-three quotient](2026-12-26-three-orders.md#constructing-the-gate-and-locating-every-bad-prime). Our chosen columns generate $\mathbf Z^3$ since the two perpendicular columns generate the saturated plane and $\gcd(A,N)=1$. Conversely the entries of $R$ together with one span the order additively. Indeed $Z_1,Z_2$ form a primitive frame, so their two coefficients can be recovered integrally from $z-Z_0$.

Since the directions do not match, the [integer $J(p,w)$](dual-cubic.md#a-bounded-support-test-away-from-matching-directions) is nonzero. Enlarge $S$ by its prime divisors and the primes dividing $6Np_1p_2$. We will make the order inert at all these primes. This excludes subpermutations there. Indeed if one conjugate matrix on reduction is a subpermutation, all three are, with the same positions by Frobenius. Their pairwise cross products are the identity, so the three multipliers in each position agree and have square one. Everything would lie in the prime field, whereas the entries generate a cubic residue field. Away from $S$ the bound by $J$ excludes all subpermutations.

## A null vector with controlled pairing

The form $C$ is integrally equivalent to $\langle1,1,-1\rangle$. Here is a direct argument. Over $\mathbf Q$ rotate $w$ to the vector obtained by appending zero to $p$. Then $w^\perp$ represents $N$, while the middle form in the factorization of $H$ takes value $-N/A^2$ on $w$. Thus $H$ and hence $C$ are isotropic over $\mathbf Q$. Split off a primitive integral null vector and a partner pairing to one. Their unimodular plane has Gram entries $0,1,1,b$, and the remaining line has norm one. Adding the last vector to the partner if needed makes $b$ odd. Subtracting a multiple of the null vector makes $b=1$, giving the assertion.

Choose a primitive null vector $t$ with $\gamma=C(e,t)>0$ prime to all of $S$. In the diagonal model use
$$
                   (m^2-n^2,2mn,m^2+n^2)
$$
or interchange the first two coordinates. At two select the order so that with $m$ odd and $n$ even the pairing is odd. If both choices failed, primitivity would make all three coordinates of $e$ odd, giving $-N\equiv1\bmod8$, impossible. At any odd prime in $S$ the displayed vectors span modulo the prime, using $(m,n)=(1,0),(0,1),(1,1)$. Choose residues independently by CRT. Divide out the content, a unit at $S$, and change sign as needed. The pair $e,t$ extends to an integral basis. Dependence modulo a prime would force that prime to divide $N$ by the two norms and to divide $\gamma$ by pairing, which we excluded.

Call the third basis vector $b$. In this new basis write
$$
        C=\begin{pmatrix}-N&\gamma&u\\\gamma&0&v\\u&v&s\end{pmatrix},
       \qquad Nv^2+2\gamma uv-\gamma^2s=-1 .
$$
Use $H$ for its inverse in this basis. In particular
$$
       H_{\cdot,2}=(a,h,\gamma^2)^t,\qquad
                 a=-\gamma v,\quad h=-Nv-\gamma u .             \tag{1}
$$
Here columns are numbered from zero. We have $\gcd(h,\gamma)=1$.

## Construct a whole line of multiplication tables

Use $e$ as identity and prescribe the fully symmetric tensor $C(xy,z)$, with the entries at $e$ fixed by $C$. Set
$$
      C(t^2,t)=0,\qquad C(t^2,b)=1,\qquad
      C(tb,b)=j,\qquad C(b^2,b)=k .
$$
These entries determine a commutative, unital integral multiplication, since $H$ is integral. In particular $t^2=a+ht+\gamma^2 b$ and $tb=H(v,1,j)^t$ in coordinates.

Associativity is equivalent to just one equation
$$
            as+hj+\gamma^2 k=(v,1,j)H(v,1,j)^t.               \tag{2}
$$
Indeed after pairing with a fourth argument this asserts $C(t^2,b^2)=C(tb,tb)$. All other rearrangements of four basis elements are automatic by symmetry, or involve the identity. In (2) the coefficient of $j^2$ on the right is $\gamma^2$, and the linear coefficient after moving $hj$ is $2va+h$, a unit modulo $\gamma$. Thus there is exactly one residue of $j$ modulo $\gamma^2$ allowing an integer $k$.

The characteristic polynomial of $t$ is
$$
                 f_L(X)=X^3-LX^2-NX-\gamma,\qquad
                 L=2h+av+\gamma^2 j .                         \tag{3}
$$
The trace is read from multiplication by $t$. To see the other coefficients, apply the functional $C(e,\cdot)$ to successive powers from degree zero to four. The results are $-N,\gamma,0,0,\gamma^2$, the last from $C(t^2,t^2)$ and (1). Applying the characteristic identity and then its product with $t$ proves (3).

As $j$ varies in its progression, $L$ runs over one full progression of step $\gamma^4$. When (3) is irreducible the algebra is a field since $1,t,t^2$ are independent. The order has index relation $[B:\mathbf Z[t]]=\gamma^2$. Nondegeneracy of the field trace represents $C(e,\cdot)$ by $g$, so $C(x,y)=\operatorname{Tr}(gxy)$ by construction.

For the matching directions use $\gamma=1$ and every integer $L$ in (3). With $Q=(-p_2,p_1)^t$, the [explicit gate](2026-12-26-three-orders.md#an-infinite-family-at-every-primitive-slope) sends $X$ to $(X+tQ(Q^t X),t^2 Q^t X)$. Its entries and one span the power order by primitivity. Enlarge $S$ by the primes of $6Np_1p_2$. Outside $S$ the last row alone rules out a subpermutation.

## Squarefree discriminants and prescribed inert primes

At each $\ell\in S$ choose $L$ such that (3) has no root modulo $\ell$. Every root must be nonzero and each nonzero argument forbids only one value of $L$. This proves irreducibility there, also proving irreducibility over $\mathbf Q$. The power order and $B$ agree locally at these primes. By CRT these choices are compatible with the progression above.

The discriminant of $B$ is $F(L)/\gamma^4$ where
$$
 F(L)=-4\gamma L^3+N^2L^2-18\gamma NL+4N^3-27\gamma^2 .
$$
As a polynomial in $L$, its numerator has discriminant $-16(N^3+27\gamma^2)^3\ne0$. Fix a permitted $L_0$ and initially write $L=L_0+\gamma^4 i$. The quotient is an integer polynomial in $i$. At each prime $\ell\mid\gamma$, its linear coefficient $F'(L_0)$ is a unit. Indeed $L_0^2\equiv-4N\bmod\ell$ because $F(L_0)\equiv0$ and $N$ is a unit. Also $F'(L_0)\equiv2N^2L_0\bmod\ell$ and $\ell$ is odd. The higher coefficients vanish modulo $\ell$. Avoid that one root as well.

Restrict $i$ to the resulting progression modulo the product of the primes just used and those of $S$. The discriminant polynomial in the final parameter is separable, cubic and never zero modulo any of the selected primes. At every other prime it has unit leading coefficient and at most three roots, with the prime exceeding three. Hence it has no fixed prime divisor. For large positive parameter its sign is negative, giving the desired signature.

Squarefree values have positive density by [Helfgott, *On the square-free sieve*, Theorem 5.1](https://arxiv.org/pdf/math/0309109#page=45) in the irreducible cubic case. In the reducible case sieve the finitely many small primes first. Outside primes of the leading coefficients, discriminants and pairwise resultants, any prime square dividing a value divides one factor of degree at most two and there are at most three roots modulo the prime square. On arguments through $Y$ such primes are $O(Y)$ apart from zero values of the factors. Those exceeding $M$ therefore cost $O(Y/M+Y/\log Y)$ arguments. The small-prime densities converge to a positive product by separability, proving the claim also in this case.

A squarefree discriminant makes $B$ maximal. The discriminants are eventually strictly decreasing, hence distinct, with absolute value growing cubically. This proves Theorem 1. $\square$

## Two examples with no zero output coordinate in the direction

Use $p=(1,4)^t$, $w=(2,2,3)^t$, $r=(0,1)^t$ and
$$
 Z=\begin{pmatrix}1&2&1\\1&1&2\\0&-2&-2\end{pmatrix},\qquad
 C=\begin{pmatrix}-17&3&3\\3&0&-1\\3&-1&0\end{pmatrix}.
$$
For these examples we allow $\gamma=3$ and check the support at three directly by [the bounded test](dual-cubic.md#a-bounded-support-test-away-from-matching-directions). The choice prime to $S$ in the theorem was for prescribing inertness.

* In (2) take $(j,k)=(7,51)$. Then $t^3=76t^2+17t+3$, $b=(t^2-8t-3)/9$ and the discriminant of $\mathbf Z+\mathbf Z t+\mathbf Z b$ is $-45047=-107\cdot421$. With $z=Z(1,t,b)^t$ take $R=(w-4z,z)$.
* For an imprimitive point in the [dual cubic](dual-cubic.md#uniqueness-including-the-content) take the ambient order $\mathcal O$ with
  $$
  C_0=\begin{pmatrix}-425&3&2\\3&0&-1\\2&-1&46\end{pmatrix},
                 \qquad (j,k)=(1587,2593521).
  $$
  Now $t^3=15118t^2+425t+3$, $b=(t^2-419t-3)/9$, and $D=2232420367=53\cdot449\cdot93811$. Write $C_0(x,y)=\operatorname{Tr}(\eta xy)$. Take $\alpha=5\eta$, so $d=125$ and $g=\eta/25$. The basis
  $$
                 1,\quad 25t,\quad -2-255t-5b
  $$
  has index $125$ and Gram matrix $C$ for $g$. Use it for $z$ in the same formula for $R$.

Both polynomials are irreducible modulo two. In both examples the coefficient order has discriminant coprime to six and $J=12$, so the gates force. The [checker](check_dual_cubic.py) verifies the integral tables, both Gram identities, the indices and the reduction tests. The content five in the second example shows why the primitive part alone need not recover a given gate.

The same check also uses the first Gram matrix with $j=1735$, $L=15628$. Take ambient basis $1,t,(b+2)/7$ and coefficient basis $1,t,b$. Here $d=\delta=7$ and the dual point has coordinates $(-119,21,-31)$, so the first congruence in (2) of [the uniqueness theorem](dual-cubic.md#uniqueness-including-the-content) alone cuts out the order.
