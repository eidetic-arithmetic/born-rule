# The linear support obstruction for PPT Schmidt number

Research manuscript, December 13, 2026.

**Theorem 1.** For $d\ge8$ the range of any positive matrix on $\mathbb C^d\otimes\mathbb C^d$ with positive partial transpose is spanned by vectors of Schmidt rank at most $d-2$.

This includes states with a product vector in the kernel of either the state or its partial transpose. It rules out reaching Schmidt number $d-1$ in these dimensions by **any** failure of spanning at rank $d-2$. In particular the obstruction to the perturbation strategy of [Johnston and Lovitz](https://arxiv.org/abs/2609.11849) does not require specifying a seed. This statement about the linear support leaves open the existence of a positive decomposition at rank $d-2$. A positive decomposition holds for small positive perturbations of separable seeds with product-free kernel by [the balanced interpolation theorem](rank-deletion.md).

## 1. Product zeros are products

Use the Kraus representation $J=\sum_i |K_i\rangle\langle K_i|$ of the given positive matrix, identifying vectors with $d$ by $d$ matrices, and put $L=\operatorname{span}\{K_i\}$. Write $x$ for input vectors and $y$ for output covectors, using $yKx$ as a complex bilinear pairing in $y,x$. Denote by $E(L)$ the projective variety of pairs $([x],[y])$ satisfying $yLx=0$.

**Lemma 2.** Every irreducible component of $E(L)$ is a product $\mathbb P(U)\times\mathbb P(Y)$ of projective linear spaces. Furthermore for any input $x\ne0$ the coefficient subspace
$$
              H_x=\operatorname{span}\{(\overline{y K_i x})_i:y\}
$$
is mapped by $z\mapsto K(z)=\sum_i z_i K_i$ to matrices whose ranges lie in $Lx$. The dual assertion holds for $H^y=\operatorname{span}\{(\overline{y K_i x})_i:x\}$, with row spaces lying in $yL$.

**Proof.** By positivity after input transpose choose $B_j$ such that
$$
          \sum_i (y K_i x)\overline{(y' K_i x')}
          =\sum_j (y B_j\bar x')\overline{(y' B_j\bar x)} .           \tag{1}
$$
This is the matrix equality of the two factorizations evaluated in the four slots. Consequently $yLx=0$ is equivalent to $y B_j\bar x=0$ for every $j$. When these equations hold, (1) gives $H_x\perp H^y$. Varying $y$ in the annihilator of $Lx$ gives the range assertion, and varying $x$ gives the row assertion.

Take a smooth coordinate patch on an irreducible component and local holomorphic lifts $x(z),y(z)$ of the two projections. Then $y(z)B_j\overline{x(z)}=0$ identically. The coefficients of its convergent series in $z,\bar z$ all vanish, so $y(z)B_j\overline{x(w)}=0$ for any two points of a smaller patch. Thus $y(z)Lx(w)=0$ there. Taking the linear spans of the two projections of the patch gives $Y L U=0$. These spans contain the projections of the whole component by Zariski density of the patch. The resulting product of projective spaces is irreducible and contains the component, hence equals it. $\square$

A general consequence is useful. If the coefficient vector $z_0$ is orthogonal to all coefficients producing rank at most $s$, then
$$
       \dim Lx\le s\ \Longrightarrow\ K(z_0)x=0,\qquad
       \dim yL\le s\ \Longrightarrow\ y K(z_0)=0 .                 \tag{2}
$$
Indeed $H_x$ or $H^y$ then consists entirely of such coefficients, by the lemma. These implications use only the equations for product zeros and positivity after transposition.

## 2. The exceptional-set test for interpolation

For $D\subseteq M_d(\mathbb C)$ of dimension $m$ and $A\in D$ of corank $r$, write
$$
          \rho_A:D\longrightarrow\operatorname{Hom}(\ker A,\mathbb C^d/\operatorname{im} A)
$$
for restriction and projection. The normal space of the corank-$r$ stratum is the target of this map, and the derivative of its equations restricted to $D$ is $\rho_A$, by taking the Schur complement of an invertible block. We call a product zero **present at** $A$ if the input line is in the kernel and the output covector line in the left kernel. In other words, a point $([x],[y])\in E(D)$ is present at $A$ if $Ax=0$ and $yA=0$. The absence of any such point is exactly transitivity of $\rho_A(D)$. Here transitivity means that at every nonzero input the space of possible images is the full target.

**Lemma 3.** Suppose $\dim E(D)\le d-4$. Suppose also that for each $r\ge1$, the projective stratum of $A\in D$ of corank $r$ at which some point of $E(D)$ is present has dimension at most $m-3-r$. Then every translate of $D$ meets corank at least two.

**Proof.** The dimension condition on $E(D)$ implies $m\ge d+2$ by projective dimension on the Segre variety. We verify the incidence bounds that suffice for the proof of Theorem 1 of [Uniform corank-two interpolation](rank-deletion.md), §1. Use $\dim\varnothing=-1$ and put $e=\dim E(D)$. Call an input line bad if $D x$ is proper. The stratum $\dim D x=d-q$ for $q\ge1$ has dimension at most $e-q+1$ by counting the projective fibers of $E(D)$. In the incidence
$$
        [A]\in\mathbb P(D),\quad [x]\in\mathbb P^{d-1},\qquad Ax=0 ,
$$
its marked preimage therefore has dimension at most
$$
                  e-q+1+m-1-d+q=m-d+e\le m-4 .
$$
The same holds for the left marking. Thus the open incidence over good lines is a projective bundle of dimension $m-2$ with positive-dimensional fibers. It is dense since the $d$ equations require dimension at least $m-2$ on every component.

Work on the smooth locus of each incidence. This only enlarges the projective bundle by a set of codimension at least two, so its Picard basis and the sections of the line bundles used in the interpolation proof are unchanged. Whenever no product zero is present at $A$, the entire marked fiber is smooth in the incidence, **even if it contains a bad line**. Indeed $D x+\operatorname{im}A=\mathbb C^d$ by transitivity of the normal restriction, so the derivative of $Ax=0$ in the two variables surjects. The same is true dually. At such matrices $\dim\rho_A(D)\ge2r-1$ by transitivity, so their marked stratum has dimension at most $m-r-1$. The matrices at which a product zero is present have marked stratum of dimension at most $m-4$ by hypothesis, adding $r-1$ to account for the line.

These are exactly the bounds used in the cited proof. In particular the only possible divisors over higher coranks lie over generic corank-two points with transitive normal restriction, where the Schur complement identifies the entire two exceptional lines. If any such divisor occurs the Picard calculation makes $D$ symmetric by a fixed left multiplication. The alternating-form test on the general good fiber and unequal intersection degrees then force the affine intersection, as proved there. $\square$

We also use the following dimension observation. Imposing $p$ scalar linear conditions on a matrix space can increase the dimension of its product-zero set by at most $p$. Indeed the old zero set is cut out in the new one by at most $p$ bilinear equations, which are hyperplanes in the Segre embedding. This applies on any fixed product of projective linear subspaces as well.

## 3. Separating a missing direction

Suppose Theorem 1 fails. Take a unit coefficient $z_0$ perpendicular to the span of all coefficients giving rank at most $d-2$. Such a vector exists since their images do not span $L$. Put
$$
        V=K(z_0),\qquad D=K(z_0^\perp)\subset L,\qquad m=\dim D.
$$
As $\ker K\subseteq z_0^\perp$, this is a hyperplane of $L$ and **no** matrix in $V+D$ has rank at most $d-2$. In particular $V$ has at most one kernel line and at most one left kernel line.

Choose lines $[x_0],[y_0]$ equal to those two lines if $V$ is singular, and arbitrary otherwise. Put
$$
     U=\{x:y_0Lx=0\},\qquad Y=\{y:yLx_0=0\},
              \qquad u=\dim U,\quad w=\dim Y .
$$
By Lemma 2 and (2), the only possible positive-dimensional components of $E(L)$ lie in
$$
          \mathbb P(U)\times\{[y_0]\}
                      \quad\text{or}\quad
                  \{[x_0]\}\times\mathbb P(Y).                       \tag{3}
$$
In fact in any product component with input dimension at least two as a vector space, every output covector in the component has $\dim y L\le d-2$ and so must kill $V$. The other case is dual. Hence apart from (3) there are at most finitely many product zeros.

The **new** product zeros $E(D)\setminus E(L)$ form a set of dimension at most two. For each such pair $yVx\ne0$, so (2) gives
$$
           \dim Lx,\ \dim yL\ \ge d-1,\qquad
           \dim Dx,\ \dim yD\ \ge d-2.
$$
Thus the fibers of either projection on the new set have dimension at most one. Take general hyperplanes in the two marked line spaces. Their product avoids $E(L)$ entirely, by (3) and finiteness of the remaining points. Accordingly on this product the set $E(D)$ has dimension at most zero by the dimension observation. But if an irreducible component of the closure of the new set had dimension at least three, its projection to the input would have dimension at least two. A general input hyperplane cuts it in dimension at least two, still with a component meeting the new set densely. Indeed for a general hyperplane the complement of that set has dimension at most the original dimension minus two after the cut. On this component the projection to the output has dimension at least one by the same fiber bound. A general output hyperplane would therefore leave dimension at least one, a contradiction.


## 4. The case $u,w\le d-3$

Here $\dim E(D)\le\max(u-1,w-1,2)\le d-4$. We verify the second condition of Lemma 3. Throughout, codimensions of matrix strata are relative to $\mathbb P(D)$ before marking a line. For corank $r$ we need codimension at least $r+2$ when some product zero of $D$ is present.

First, for $r\ge7$ the estimate holds without any further condition. Take an $(r-1)$-space in the kernel of $A$ avoiding $[x_0]$ and one of the same dimension in the left kernel avoiding $[y_0]$. The product zeros of the restriction of $L$ to those spaces form at most a finite set by (3). Since the corresponding Segre variety has dimension $2r-4$, there must be at least $2r-4$ independent linear conditions to cut its dimension to zero or less. Thus
$$
                        \dim\rho_A(D)\ge2r-5\ge r+2                  \tag{4}
$$
after deleting one dimension, as required by the normal derivative bound.

### Only new product zeros are present

If no point of $E(L)$ is present, the normal restriction of $L$ is transitive. Hence $\dim\rho_A(D)\ge 2r-2$, sufficient for $r\ge4$. For $r\le3$ we count inputs $[x]$ participating in new product zeros. If $\dim D x=d-q$, then $1\le q\le2$ and the set of these inputs has dimension at most $3-q$, since the fiber of new zeros over each one is a nonempty open subset of a projective $(q-1)$-space, and the new set has dimension at most two. Imposing $Ax=0$ costs $d-q$ conditions on $D$, giving codimension at least $d-3\ge5$ even after varying $x$.

### An old product zero occurs away from $([x_0],[y_0])$

By transposition suppose $([x],[y])\in E(L)$ is present with $[x]\ne[x_0]$. There are only finitely many possibilities for $[y]$ by (3), so work with one fixed $y$. Put $a=\dim yL\ge3$. Since $Vx\ne0$, (2) gives $Lx=\ker y$. On this stratum both $yA=0$ and the corank equations hold. In $L$, the joint derivative of these equations has rank at least
$$
                                a+(r-1).
$$
In fact the output $y\,\dd A$ can be varied freely in $yL$ using $H^y$, which kills $x$ by Lemma 2. The normal derivative evaluated on $x$ fills $(\ker y)/\operatorname{im} A$, of dimension $r-1$. Here $x$ is used at the point to test the normal derivative. It need not be fixed throughout the stratum. Restriction to $D$ loses at most one rank, so this proves the needed bound if $a\ge4$.

If $a=3$ then $yV=0$ by (2), so the whole coefficient subspace $H^y$ is retained in $z_0^\perp$. Whenever $D x=Lx$ the same joint rank bound thus holds already in $D$, giving $r+2$. If $D x\ne Lx$ then $\dim Dx=d-2$ and $[x]$ participates in a new pair. As just shown, such inputs have dimension at most one. For each one the equations $Ax=0$ and $yA=0$ cost $(d-2)+3$ independent conditions on $D$, again by the retained $H^y$. Even after varying $x$ the codimension is at least $d$, sufficient for $r\le6$.

### The only old product zero present is $([x_0],[y_0])$

Now the normal restriction of $L$ has at most a finite product-zero set, so $\dim\rho_A(D)\ge2r-3$ as in (4), using the full two $r$-spaces. This suffices for $r\ge5$. For $r\le4$ the fixed equations $Ax_0=0$ and $y_0 A=0$ have joint rank
$$
                  \dim Lx_0+\dim y_0L=(d-w)+(d-u)\ge6
$$
on $L$ by orthogonality in Lemma 2. If both dimensions are at most $d-2$, both coefficient spaces are retained by (2), so the rank is unchanged on $D$. Otherwise losing one rank still leaves at least six. This completes the codimension estimates.

Lemma 3 now supplies a matrix of rank at most $d-2$ in $V+D$, contrary to the missing direction.

## 5. A large exceptional space

By transposing if necessary suppose $u>d-3$. Then $a=\dim y_0 L=d-u\le2$ and $y_0 V=0$ by (2). Impose $y_0 K=0$ on $K\in D$, giving a subspace $D_1$. Choose a general vector space complement $Y_1$ to $\mathbb C y_0$ among the output covectors. On the product of all input lines with $\mathbb P(Y_1)$ the old zero set for $L$ has dimension at most $\max(-1,w-2)$, by (3) and avoidance of the remaining finite points. Passing to $D_1$ increases this by at most $a+1$.

If $w\le d-a-2$ the resulting dimension is at most $d-3$. As $\mathbb P(Y_1)$ has dimension $d-2$, a general $y\in Y_1$ has $yD_1$ equal to the entire row space. Choose $K\in D_1$ with $yK=-yV$. Then $V+K$ has independent left kernels $y,y_0$, a contradiction.

Otherwise $\dim Lx_0=d-w\le a+1\le3$ and $Vx_0=0$ by (2). Impose $Kx_0=0$ additionally on $D_1$ to obtain $D_2$. The total codimension in $L$ is at most $1+2+3=6$. Take a general complement $X_1$ of $\mathbb C x_0$ among the inputs. On $\mathbb P(X_1)\times\mathbb P(Y_1)$ the original zero set for $L$ is empty. The zero set for $D_2$ has dimension at most $5<d-2$. Thus for general $x\in X_1$ the space $D_2 x$ projects surjectively onto $Y_1^*$. Since both $Vx$ and $D_2 x$ lie in $\ker y_0$, which maps isomorphically onto $Y_1^*$, we can choose $K\in D_2$ with $Kx=-Vx$. The matrix $V+K$ now kills both $x_0$ and $x$, once again a contradiction. This proves Theorem 1. $\square$

The cutoff $8$ is a sufficient one from the incidence estimates. The argument does not assert failure below it. Its two ingredients have different roles. Positivity after transpose differentiates a missing direction from all low-rank coefficient subspaces attached to product zeros. Algebraic interpolation excludes the remaining possibilities even when those subspaces provide no information, as happens for a product-free kernel.

