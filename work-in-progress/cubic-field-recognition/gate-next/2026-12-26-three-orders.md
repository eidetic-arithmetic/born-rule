# Three outputs and generators of the cubic codifferent

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Gate-level probability test](2026-12-26-three-test.md#classification-of-individual-gates) · [The split-two obstruction](2026-12-26-split-two.md#the-result)

## The order criterion

For an order $B$ in a mixed cubic field $K$ let $B^\vee=\{x\in K:\operatorname{Tr}(xB)\subseteq\mathbb Z\}$ be its trace dual, or codifferent. Write $\sigma$ for the real place and $\tau$ for a marked nonreal place. All suborders below contain one and have full rank.

**Theorem 1.** The orders $\mathcal O$ of minimum three are exactly the overorders of the following arithmetic data that pass the last finite test.

1. Choose a suborder $B\subseteq\mathcal O$ and a generator $g$ with $B^\vee=gB$, $\sigma g>0$.
2. Require $N=-\operatorname{Tr}g=p_1^2+p_2^2$ with $\gcd(p_1,p_2)=1$ and $p_1p_2\ne0$. Choose such a column $p$. Take any integral $r$ with $\det(p,r)=1$, and write $A=p^tr$, $T=r^tr$. Thus $NT-A^2=1$.
3. On a basis $u=(1,u_1,u_2)^t$ of $B$, let $C$ be the Gram matrix of $\operatorname{Tr}(gxy)$ and $H=C^{-1}$. With $e=(1,0,0)^t$, take the positive rank-three quotient of the integral Gram matrix
$$
                 J=\begin{pmatrix}
                       N&Ae^t\\
                       Ae&Tee^t+H
                    \end{pmatrix}.                           \tag{1}
$$
It always has an integral orthonormal basis. In that basis the four generating columns are $(w,Z)$, where $Z$ has three columns. Put
$$
             z=Z u,\qquad R=(w,z)(p,r)^{-1}=(a,b).           \tag{2}
$$
4. At every maximal ideal of $B$ containing $p_1p_2/g$, require at least three nonzero entries in the reduction of $R$.

For a fixed $B$ with such a generator, the possible $g$ of positive real sign run through a single cyclic unit orbit. The proof recovers *every* forcing three-output matrix up to signed permutations of outputs. The final test is invariant under those signs and permutations, as well as under choice of basis of $B$ and companion $r$. This is an existence criterion and a parametrization. It does not bound the search over suborders or powers of the unit for a specified $\mathcal O$.

The [matrix criterion](2026-12-26-three-test.md#classification-of-individual-gates) is what allows this arithmetic description to use just a finite residue test. In particular the determinant and support conditions below suffice for arbitrary lists and the coordinate-root row experiments.

## A self-dual lattice is an order here

**Lemma 2.** Suppose a full lattice $L\subseteq\mathcal O_K$ contains one and the pairing $\langle x,y\rangle=\operatorname{Tr}(gxy)$ is integral unimodular on $L$. If $3\nmid\operatorname{Tr}g$, then $L$ is closed under multiplication.

*Proof.* Write $D(x,y,z)=\operatorname{Tr}(gxyz)$. For $x\in L$, Cayley–Hamilton in the cubic field gives $D(x,x,x)\in\mathbb Z$ from $\langle x,x\rangle,\langle x,1\rangle,\langle1,1\rangle$. More precisely its expression in lattice coordinates is a cubic polynomial with **integer coefficients**. Indeed $\operatorname{Tr} x$, the second elementary symmetric function and the norm of $x$ are the characteristic coefficients of the multiplication matrix on $\mathcal O_K$. Thus the coefficient of $s$ in $D(x+sy,x+sy,x+sy)$ gives $3D(x,x,y)\in\mathbb Z$.

Take a basis $u_0=1,u_1,u_2$ of $L$, possible since one is primitive in the maximal order. Let $(H_{ij})$ be the inverse Gram matrix. Modulo three, the only possibly nonzero entries of $3D$ on this basis are permutations of
$$
                  X=3D(u_1,u_1,u_2),\qquad Y=3D(u_1,u_2,u_2).
$$
For $v\in L$ we have
$$
               \operatorname{Tr}(v)=\sum_{i,j}H_{ij}D(v,u_i,u_j)
$$
by computing the rational multiplication trace in this basis. Multiply by three and use $v=u_1,u_2$ to obtain
$$
   \begin{pmatrix}2H_{12}&H_{22}\\H_{11}&2H_{12}\end{pmatrix}
       \binom{X}{Y}=0\pmod3 .
$$
Its determinant is congruent to $-\det(H)\operatorname{Tr}g$, by the complementary minor formula. This is a unit modulo three. Hence $D$ takes integral values on $L$, and self-duality gives $xy\in L$ for all $x,y\in L$. $\square$

## Recovering the order and generator from a gate

Let $R$ be any forcing three-output matrix. The [input floor](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex#L150-L158) gives two inputs, and all six entries are nonzero by the matrix criterion. The matrix is nonrational. Take the [common primitive direction](2026-12-26-split-two.md#the-common-integral-vector) $p$ with $w=Rp\in\mathbb Z^3$. Neither coordinate of $p$ vanishes, since otherwise one column of $R$ is an integral vector of norm one. The vector $w$ is primitive, since the reduced gate has rank two at each prime. Now use $r,A,T$ from the theorem, and put $z=Rr$. We have $A\ne0$ since $N\ge2$ and $NT-A^2=1$.

For distinct embeddings $s,t$ the mixed identities give
$$
               w^tw=N,\qquad w^tz=A,\qquad
               s(z)^tt(z)=T .
$$
Put $h=z^tz-T$. Its real embedding is $\|\sigma z-\tau z\|^2>0$ by the mixed identities and the fact that $z$ is nonrational. Let $L=\mathbb Z+\sum_i\mathbb Zz_i\subseteq\mathcal O$. It has rank three. Indeed the three columns $(1,s(z)^t)^t$ have Gram matrix $\operatorname{diag}(s(h))$ for the pairing $\operatorname{diag}(-T,1,1,1)$, so are independent.

Choose a basis $u$ of $L$ starting with one, write $z=Zu$ with $Z$ integral, and put $H=Z^tZ-Tee^t$. Then
$$
                     s(u)^t H t(u)=
              \begin{cases}0&s\ne t,\\ s(h)&s=t.\end{cases}
$$
Inverting the embedding matrix identity gives $C=H^{-1}$ the Gram matrix of $\operatorname{Tr}(gxy)$ for $g=1/h$ on $L$.

The $z_i$ are rationally independent since they span one by $w^tz=A$. Their lattice has index $|A|$ in $L$, since $1=w^tz/A$ and $w$ is primitive. Hence $|\det Z|=|A|$. We have
$$
 H=Z^t\left(I_3-\frac{T}{A^2}ww^t\right)Z,\qquad
 \det H=A^2-TN=-1.
$$
Thus $C$ is integral unimodular. Inverting the middle factor gives $I_3-Tww^t$, so
$$
 \operatorname{Tr}g=e^t C e
   =w^t(I_3-Tww^t)w/A^2=-N.
$$
Since $p$ is primitive, $3\nmid N$ by reduction of a sum of two squares. Lemma 2 makes $L$ an order $B$, with $B^\vee=gB$ by unimodularity. As $z=Rr$ and (2) recovers $R$, this is exactly the order generated by the gate entries. The coefficient columns already have Gram matrix (1).

## Constructing the gate and locating every bad prime

Conversely start with the stated arithmetic data. The form $C$ is integral unimodular and has signature $(2,1)$ because the real coefficient of $g$ is positive and the conjugate pair contributes one positive and one negative direction. Thus $\det C=\det H=-1$. Taking the Schur complement at $N$ in (1) leaves
$$
                              H+ee^t/N .
$$
The line of $Ce$ is negative for $H$, with squared length $-N$, and has orthogonal complement $\ker(e^t)$. The displayed matrix kills the line and is positive definite on the complement. Thus $J$ is positive semidefinite of rank three.

Its integral kernel is generated by $(A,(Ce)^t)^t$, primitive by unimodularity of $C$. In the quotient by that kernel the last three generators have index $|A|$. Their Gram determinant is
$$
                        \det(H+Tee^t)=-1+TN=A^2 .
$$
Hence the quotient is a positive integral unimodular lattice of rank three. It has an integral orthonormal basis by the [unit-vector argument](2026-12-26-six-upper.md#representing-the-gram-matrix), unique up to signed permutations. This produces $(w,Z)$ in (1). All steps are finite integer lattice calculations. A change of basis of $B$ starting with one acts by the inverse transpose on its coefficient vectors. Replacing $r$ by $r+mp$ replaces $z$ by $z+mw$ and gives the Gram matrix for the new $A,T$. Formula (2) is unchanged up to signed outputs.

The embedding identity for $H$ above follows by inverting $C=\sum_s s(g)s(u)s(u)^t$. Consequently $w^tz=A$ and $s(z)^tt(z)=T$ for distinct embeddings, so the matrix in (2) is lossless. In the field itself $z^t z=T+1/g$, whence
$$
           R^tR-I_2=\frac1g
               \binom{-p_2}{p_1}\begin{pmatrix}-p_2&p_1\end{pmatrix}.     \tag{3}
$$
In particular $1/g\in B$, and $R$ is nonrational, since any rational isometry also has ordinary Gram $I_2$. If an entry were zero then the other entry of its row would be rational because $Rp=w$ with $p_1p_2\ne0$. An all-zero row would leave a rational square gate. Otherwise this rational entry is a nonzero integer, necessarily $\pm1$, so its column is rational and $Rp=w$ forces the other column rational as well. This proves that all entries are nonzero.

A reduced subpermutation would make the off-diagonal entry of (3) zero. This explains the finite list in step 4. All other primes are harmless, and at primes on that list rank two makes a subpermutation equivalent to having just two nonzero entries. This proves both directions by the matrix criterion. Finally, two generators of $B^\vee$ differ by a unit of $B$, whose real-positive subgroup is infinite cyclic by the unit theorem and the mixed signature. $\square$

## Testing a single element instead of a suborder

Equivalently, enumerate $h\in\mathcal O$ with $\sigma h>0$ and $-\operatorname{Tr}(1/h)$ a sum of two nonzero coprime squares. For fixed $h$ there are only finitely many candidate suborders, since
$$
     h\mathcal O^\vee\subseteq B\subseteq\mathcal O,\qquad
     N_{K/\mathbb Q}(h)=|\operatorname{disc}(\mathcal O)|[\mathcal O:B]^2 .
$$
Indeed $h B^\vee=B$, trace duality reverses inclusions and the norm follows by taking covolumes. Reject failures of either necessary condition. Enumerate the intermediate lattices, testing $1\in B$ and $h B^\vee=B$. Lemma 2 proves the multiplication condition automatically. The preceding construction and the residue test finish this finite check for $h$. Bounding $h$ in a negative instance would give a terminating decision procedure from the input order alone.

## An infinite family at every primitive slope

For any coprime positive integers $u,v$, put $Q=(u,v)^t$ and $N=u^2+v^2$. Let $t$ have irreducible monic polynomial
$$
             f(X)=X^3-LX^2-NX-1,\qquad L\in\mathbb Z ,
$$
of negative discriminant. For $B=\mathbb Z[t]$, $g=t^{-2}/f'(t)$ generates the codifferent, since $t$ is a unit and the coefficient of $t^2$ is extracted by $\operatorname{Tr}(\cdot/f'(t))$. In the power basis the matrices are
$$
 C=\begin{pmatrix}-N&1&0\\1&0&0\\0&0&1\end{pmatrix},
 \qquad
 H=\begin{pmatrix}0&1&0\\1&N&0\\0&0&1\end{pmatrix}.
$$
Take $p=(v,-u)^t$. The representation (1) uses $w=(p,0)^t$, $Z_0=(r,0)^t$, $Z_1=(Q,0)^t$, $Z_2=(0,0,1)^t$, where appending zero denotes extending a two-vector. It gives the following gate on a column $X=(x,y)^t$.
$$
                 R X=\binom{X+tQ(Q^tX)}{t^2 Q^t X}.          \tag{4}
$$
Every entry has positive real embedding, since $f(0)=-1$ and $f$ has one real root.

**Corollary 3.** The gate (4) forces Born precisely when
$$
                           \gcd(1+LN,uv)=1 .
$$
Indeed outside primes dividing $uv$ the last row has both entries nonzero. At a prime over a divisor of $uv$, one of $u,v$ survives, $N$ is a unit, and the gate is a subpermutation exactly if $1+Nt=0$ there. Such a prime over a rational prime $\ell\mid uv$ exists exactly when $f(-1/N)=-(1+LN)/N^3$ vanishes modulo $\ell$, since the power basis admits precisely the indicated evaluation. This proves the equivalence.

For each $Q$ all multiples $L$ of $uv$ with $L\ge N^2$ work. There is no rational root since $f(\pm1)\ne0$, and $L^2N^2-4L^3-18LN+4N^3-27<0$. The discriminants are unbounded in absolute value. At $(u,v,L)=(1,2,8)$ this gives a fully positive three-output gate over the order of discriminant $-695$. At $(1,2,7)$ the prime over two with $t\mapsto1$ obstructs the gate. The [exact checker](check_three_orders.py) verifies the parameter identities and these two examples.
