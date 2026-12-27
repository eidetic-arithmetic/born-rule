# An annulus of possible roots for the law on a shared image

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Nonquadratic surplus criterion](nonquadratic-images.md#an-exact-criterion-with-one-nonperiodic-hyperplane) · [Similarities](shared-kernel.md#the-test-on-the-group-of-relative-maps) · [Checks](check_relative_powers.py)

## An exact test when the relative maps change shape

Use the shared hyperplane setting of the [convolution theorem](shared-kernel.md#the-test-on-the-group-of-relative-maps). Thus the unital rational algebra is $\operatorname{End}_K(M)$, the return $U$ is nonsingular hyperbolic, and the common mixed image $W$ has infinite orbit with normals spanning dimension at least three. All nonzero mixed letters have the same kernel. This time write them
$$
                         c_i T^{d_i}D,\qquad d_i\in\mathbb Z ,
$$
where $D$ maps onto $W$, $T\in\mathrm{GL}_K(W)$ and $c_i\in K^\times$. Only the actual letters and $U$ need preserve the lattice. Absorb the lowest power into $D$ so $\min_i d_i=0$.

After the finite-place and equality tests, fix an embedding $\tau$ with $r<1$ in the [spectral test](hyperplane-spectrum.md#the-spectral-test). Put
$$
   p(z)=\sum_i |\tau c_i|^2 z^{d_i},\qquad
   a=\min_{\lambda\in\operatorname{Spec}(\tau T)}|\lambda|^2,\qquad
   b=\max_{\lambda\in\operatorname{Spec}(\tau T)}|\lambda|^2 .
$$

**Necessary condition.** The polynomial $p$ must have a root in the closed annulus
$$
                            a\le |z|\le b.                        \tag{1}
$$
This direction has no contact, diagonalizability or multiplicity restriction.

**Sufficient condition.** Suppose $a<b$ and there are nonzero positive semidefinite symmetric or Hermitian forms $A,B$ with
$$
                      A(Ty)=aA(y),\qquad B(Ty)=bB(y)
$$
at $\tau$. Suppose at each nonzero $K$-contact $y\in W\cap U^{-k}W$, $k\ne0$, both forms vanish or
$$
                  0<L\le A(y)/B(y)\le H,\qquad H/L<b/a           \tag{2}
$$
for fixed $L,H$. Then (1) suffices, **including both boundary circles**. In fact it suffices to have two such eigenforms with distinct positive factors enclosing the root, even if their factors are not extremal.

The root test is finite over the reals once these hypotheses are available. The contact inequalities are hypotheses, verified for an infinite family [below](#a-sharp-interval-on-six-counters). If neither a finite place nor an infinite place with $r=1$ passes, and all embeddings with $r<1$ satisfy the sufficient hypotheses, existence is decided by testing (1) at these embeddings. All successes give multiple laws.

## Why no other root can help

The criterion asks for a nonzero nonnegative surplus $f$ on $W$, homogeneous under $K$-scalars with factor $|\tau c|^2$, constant at contacts and with
$$
                  p(R)f=Q,\qquad (Rf)(y)=f(Ty),                  \tag{3}
$$
for a quadratic form $Q$. This uses a section of $D$ and the scalar rule. Since $p(0)>0$, positivity gives $0\le f(y)\le Q(y)/p(0)$ on $K$-vectors.

Assume (1) fails. On the finite-dimensional space of quadratic forms, every eigenvalue of $R$ has modulus in $[a,b]$, by triangularization and pairwise products of eigenvalues, conjugating one factor for Hermitian forms. Thus there is a quadratic $q$ with $p(R)q=Q$. For fixed $y$ consider the two-sided sequence $s_k=(f-q)(T^k y)$. It satisfies the homogeneous recurrence with characteristic polynomial $p$. For some fixed $N$,
$$
            |s_k|\ll_y (1+|k|)^N
            \begin{cases}
               b^k&k\ge0,\\
               a^k&k<0
            \end{cases}
$$
by Jordan form and the bound on $f$. No characteristic root can occur. Indeed project the vector of consecutive entries to any generalized eigenspace of the companion matrix. A nonzero component violates the forward bound if its root has modulus greater than $b$ and the backward bound below $a$. A constant polynomial gives $s=0$ directly. Hence $f=q$, contradicted by the [quadratic contact lemma](hyperplane-spectrum.md#a-quadratic-surplus-can-live-only-on-a-pencil).

## A positive reading from one complex root

Fix $p(z)=0$, $s=|z|$ as in (1). On the union of contact lines with $A,B>0$, no two projective points are related by a nonzero power of $T$. Indeed each step multiplies the ratio by $a/b$, so (2) precludes a return, including to the initial point.

We first find a nonzero semidefinite $q$ such that for every contact $y$
$$
                         q(T^j y)\ge s^j q(y)\qquad(j\in\mathbb Z). \tag{4}
$$
At $s=a$ take $A$, at $s=b$ take $B$. For $a<s<b$ put $q=u A+B$. On a contact with $B(y)>0$, inequality (4) for $j=1,-1$ is exactly
$$
          \frac{a}{b}\frac{b-s}{s-a}\le
                   u\frac{A(y)}{B(y)}\le \frac{b-s}{s-a}.
$$
One positive $u$ fits all contacts by (2). For fixed $y$ the sequence
$s^{-j}q(T^j y)$ is convex in $j$, being a nonnegative sum of two exponentials. Comparison with the two neighbors of zero suffices for all integer $j$.

For such a contact $y$ put
$$
                   f(T^j y)=q(T^j y)-q(y)\operatorname{Re}(z^j).
$$
On the other orbits put $f=q$, and set $f(0)=0$. This is unambiguous and homogeneous, since replacing the contact representative by a scalar multiplies both terms by the required factor. All contacts have value zero, including those with $A=B=0$. Inequality (4) gives nonnegativity. Finally $p(R)f=p(R)q$, since the correction is killed on the entire orbit in both directions. This is a nonzero positive semidefinite form by the constant coefficient of $p$. Thus (3) gives the required law. In particular neither the angle nor the multiplicity of the complex root poses a further obstruction.

## A sharp interval on six counters

Use $\alpha=(3+\sqrt5)/2$, $K=\mathbf Q(\sqrt5)$, $U=\operatorname{diag}(\alpha,\alpha^2,\alpha^3)$, $W=\{x_1+x_2+x_3=0\}$, $P=3I-\mathbf1\mathbf1^t$ on $\mathbb Z[\alpha]^3$, as in the [rotation family](shared-kernel.md#a-complete-family-on-six-integer-counters). Fix any $h\ge1$. In the coordinates $(x,-x-y,y)$ of $W$, take $T$ to be diagonal with entries $\alpha^h,\alpha^{-h}$ in the unimodular basis
$$
                          (-1,1),\quad(-2,1).
$$
For any finite list of $(d_i,l_i)\in\mathbb Z_{\ge0}\times\mathbb Z$ with a zero $d_i$, use mixed letters $\alpha^{m+l_i} T^{d_i}P$, for effectively sufficiently large $m$. Put $\beta=\alpha^{-2}$. The exact test is
$$
        \sum_i\beta^{l_i} z^{d_i}=0\quad\text{for some}\quad
                           \beta^h\le |z|\le\beta^{-h}.            \tag{5}
$$
In particular for the two maps $\alpha^mP,\alpha^{m+l}TP$ there are multiple laws precisely for
$$
                                 -h\le l\le h.
$$
Outside that interval there is no law. The relative map on projective space is unchanged throughout.

Indeed the zero-exponent letter gives the full algebra and excludes all finite places as in the rotation family with $L=1$. The real embedding with $\alpha>1$ expands, and at $\tau\alpha=\alpha^{-1}$ the radius is less than one for large $m$ by the same norm estimate. The eigenforms are $|\tau(x+2y)|^2$ and $|\tau(x+y)|^2$. At a contact $x/y=\alpha^k$, so their ratio is between one and four. Since $b/a=\alpha^{4h}>4$, (2) holds uniformly. This proves (5). The two-letter case uses the single negative root $-\beta^{-l}$.

## Several commuting transformations

There is a multivariable version of the necessary condition. Write the letters $c_i T^{d_i}D$ for commuting invertible transformations $T_1,\ldots,T_l$ of $W$, with $d_i\in\mathbb Z^l$, one of them zero. Write $p(z)=\sum_i|\tau c_i|^2 z^{d_i}$ in Laurent monomials. Simultaneously triangularize the $T_j$ at $\tau$ over $\mathbb C$. For each common diagonal position $t$ take the vector
$$
                   v_t=\big(\log|\lambda_{jt}|^2\big)_{1\le j\le l}.
$$
Then a necessary condition on the embedding is
$$
               p(z)=0,\qquad
        (\log|z_j|)_j\in\operatorname{conv}\{v_t\},\quad
                                z\in(\mathbb C^\times)^l .        \tag{6}
$$
Using separate annuli would lose the joint constraint.

Indeed use the commutative unital Banach algebra of sequences on $\mathbb Z^l$ with convolution and norm
$$
                \|u\|=\sum_m |u_m|\,\|\tau T^m\|_{\rm op}^2.
$$
The weight is submultiplicative. This algebra acts by absolutely convergent sums of substitutions $y\mapsto T^m y$ on the functions on nonzero $K$-vectors with finite norm $\sup_y |f(y)|/\|\tau y\|^2$. Equation (3) still gives this bound on $f$. Quadratic forms span a closed invariant space. Thus invertibility of $p$ again contradicts the quadratic contact lemma.

A multiplicative character is specified by nonzero $z_j$ since the coordinate point masses are invertible and the Laurent polynomials dense. Applying its norm bound to all positive multiples of $m$ and taking roots gives
$$
              |z^m|\le\operatorname{spr}(\tau T^m)^2
                       =\exp\big(\max_t\langle m,v_t\rangle\big).
$$
Conversely these inequalities give a bounded character by summation, since the spectral radius is bounded by the operator norm. By separation of convex sets, the inequalities for integer $m$ are exactly the convex hull condition in (6). The maximal ideal theorem proves necessity.

For example if $\log|z|=v_t$ and a nonzero semidefinite form $A$ scales by $\exp(\langle m,v_t\rangle)$ for all $T^m$, the same proof as (4) gives sufficiency provided that every projective contact with $A>0$ has no other contact along its $\mathbb Z^l$-orbit and no nonzero stabilizing time. Use $q=A$ and $\operatorname{Re}(z^m)$ in the construction. More generally one can allow any contact return $m$ on this support with $z^m/|z^m|=1$, since the assignments agree at every shift. At interior points of the convex hull, (6) alone has not been shown sufficient.
