# The sum can be quadratic when neither term is

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Separating the terms](separate-images.md#a-finite-certificate-for-several-mixed-maps) · [A moving hyperplane](hyperplane-spectrum.md#the-spectral-test) · [Checks](check_nonquadratic_images.py)

## An exact criterion with one nonperiodic hyperplane

Let $K$ be a number field and $M=K^n$. Assume the [list gate](2026-12-26-all-paired.md#the-gate-and-the-criterion)
has nonsingular hyperbolic return $U$ and mixed maps $A_i$ of arbitrary
rank, preserving a full integer lattice. Assume the unital rational
algebra is $\operatorname{End}_K(M)$ and some mixed image $W$ is a
hyperplane with infinite orbit under $U$. Write $W_i=A_i M$. At an
embedding $\tau$ use the operator $\Phi(Q)=Q\circ U+2\sum_i Q\circ A_i$
on symmetric or Hermitian forms and let $r$ be its spectral radius.

**Theorem.** There is a law on all lists exactly when one of the
following occurs.

1. There is a [passing finite place](hyperplane-spectrum.md#the-spectral-test).
2. At an infinite place $r=1$.
3. At an infinite place $r<1$, and on the union of mixed images
   $\bigcup_i W_i$ over $K$ there is a nonnegative, nonzero function
   $b$ satisfying
   $$
   \begin{aligned}
      b(cx)&=|\tau c|^2 b(x) &&(c\in K),\\
      b(U^k x)&=b(x) &&(k\in\mathbb Z,\ x,U^kx\in\textstyle\bigcup_i W_i),\\
      S(x)&=2\sum_i b(A_i x) &&\text{is a quadratic form at }\tau .
   \end{aligned}                                                    \tag{1}
   $$

The third condition is a functional criterion. It need not reduce to
the [finite test on individual quadratic forms](separate-images.md#a-decision-in-arbitrary-image-dimension).
The example below gives the two different answers. The domain of $b$
in (1) consists of the original vectors over the number field. No
continuity assumption on that domain is part of the list problem.

**Proof.** Sufficiency in the first two cases is as in the
[spectral test](hyperplane-spectrum.md#a-positive-operator-and-the-orbit-condition).
In case 3 form $H=\sum_{t\ge0}\Phi^t(S)$, positive definite since its
kernel is invariant and $S$ is nonzero positive semidefinite. Extend
$b$ to all vectors over $K$ by constancy along the $U$-orbits, assigning
zero to orbits missing the domain. Then $f=H+b$ satisfies the split
equation and $\sum_i f(A_i x)$ is quadratic. Its parallelogram identity
is precisely the remaining joint balance. Normalize $f$ on each list.

Conversely, when 1 fails, use the [arbitrary-rank bound](hyperplane-spectrum.md#further-mixed-maps-of-arbitrary-rank).
It gives an embedding with $r\le1$ and $U^j\to0$, and averaged readings
$p$ on mixed images and their forward pure translates. The function
$q(x)=\sum_i p(A_i x)$ is nonzero and quadratic on each of those
spaces. It satisfies the joint parallelogram identity between any two
such spaces. Suppose $r<1$. Put $R=W\cap UW$.

If one of the spaces $Z=U^j W_i$, $j\ge0$, projects onto $M/R$, then
$q$ is quadratic on all of $M$. Indeed use the
[half-translation argument](separate-images.md#why-the-readings-separate)
with $W,UW,Z$. Now
$$
                        H=2\sum_{a\ge0} q\circ U^a
$$
is a nonzero positive semidefinite form. On each mixed image take
$b=p-H$. It is nonnegative by the averaged split, homogeneous under
$K$-scalars and agrees at every contact by telescoping. Its total is
$S=H-\Phi(H)$, quadratic and nonzero since $r<1$. This proves (1).

If there is no such $Z$, all $U^j W$ contain $R$. They form an infinite
pencil and every mixed image projects to dimension at most one modulo
$R$. Transport a positive form from $W/R$ around its projective orbit
in $M/R$ with zero elsewhere, as in the
[pencil construction](hyperplane-spectrum.md#further-mixed-maps-of-arbitrary-rank).
Its pullback satisfies (1), completing the proof. $\square$

## Nine counters with opposite answers and the same mixed images

Take the real cubic unit $\alpha$ of $X^3-2X^2+X-1$,
$K=\mathbb Q(\alpha)$ and $\mathbb Z[\alpha]^3$.
Write $W=\{x_1+x_2+x_3=0\}$ and identify $(a,-a-c,c)$ with $(a,c)$
on $W$. Use the involution $J(a,c)=(-a,c)$. For any $m\ge11$ and
integer $l\ge0$ use
$$
    U=\operatorname{diag}(\alpha,\alpha^2,\alpha^3),\quad
    P=3I-\mathbf1\mathbf1^T,\quad
    D=\alpha^m P,\qquad E_l=\alpha^l J D .
$$
Use just $D,E_l$ as the mixed letters. Both have image $W$, kernel
$K\mathbf1$, and full rank on $W$. The return is a lattice automorphism.

**Claim.** There are multiple laws for $l=0$ and no law for any $l>0$.
For $l=0$ there is no nonzero compatible family of quadratic surpluses,
even though (1) holds. At the complex place increasing $l$ strictly
shrinks the second letter and leaves the first and the return unchanged.

The powers on the diagonal generate the cubic field with distinct
minimal polynomials, having distinct real roots. The nonzero entries
of $P$ therefore give the full matrix algebra together with the
diagonal fields. The eigenvalue $3\alpha^m$ of $D$ excludes every
finite place away from three. At three,
$\operatorname{tr}(DU)=2\alpha^{m+1}(1+\alpha+\alpha^2)$ is a unit
since $1+\alpha+\alpha^2=(\alpha-1)^2$ on reduction and $\alpha=1$
cannot solve the cubic there.

The real place expands. At the complex place write
$\beta=|\tau\alpha|^2=1/\alpha<3/5$. Using the Euclidean operator
norm for $U$ and squared Frobenius norms $18,30$ for $P,JP$ gives
$$
                 r\le\beta+2\beta^m(18+30\beta^l)<1.
$$
The normals of $W,U^{-1}W,U^{-2}W$ are independent by Vandermonde,
and the orbit is infinite. Thus the
[quadratic pencil condition](hyperplane-spectrum.md#a-quadratic-surplus-can-live-only-on-a-pencil)
precludes every nonzero quadratic surplus on $W$.

For $l>0$ any function in (1) would satisfy
$$
                    b(y)+\beta^l b(Jy)=Q(y)\qquad(y\in W)
$$
for a quadratic $Q$, by evaluating $S/2$ on a linear section of $D$.
Replace $y$ by $Jy$ and eliminate $b(Jy)$. The determinant
$1-\beta^{2l}$ is nonzero, forcing $b$ itself to be quadratic on $W$.
This is impossible.

For $l=0$ put $Q(a,c)=|\tau a|^2+|\tau c|^2$ and use the **real**
embedding to choose the multiplier
$$
 b(a,c)=Q(a,c)
   \begin{cases}
        0 & ac>0,\\
        1 & ac<0,\\
        1/2 & ac=0.
   \end{cases}
$$
Multiplication by a nonzero field scalar preserves this sign.
We have $b(y)+b(Jy)=Q(y)$. For $k\ne0$ a contact $x,U^k x\in W$
with $x\ne0$ forces $a/c=\alpha^k$ by the two plane equations.
At the second hit this ratio is $\alpha^{-k}$. Both signs are positive,
so both values vanish. Thus all of (1) holds with $S=2Q\circ D$.
This gives a law and [singularity gives another](partial-fitting.md#finiteness-and-the-obstruction).

For instance the two vectors with coordinates $(2,1),(1,0)$ on $W$
have surplus $0,1/2$ and their sum and difference both have surplus
zero. Thus even a single summand violates the parallelogram identity.
The [checker](check_nonquadratic_images.py) verifies these values,
the norm bounds and the paired cancellation on 1,331 inputs.
