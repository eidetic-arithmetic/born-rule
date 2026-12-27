# Five is never the minimum

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [The test at two](four-at-two.md#a-test-modulo-four) · [The five-output construction](five-or-six.md#the-classification) · [Three outputs](2026-12-26-three-orders.md#the-order-criterion) · [Checks](check_four_or_six.py)

## The output theorem

Let $\mathcal O$ be an order in a cubic field with one real place $\sigma$ and a nonreal embedding $\tau$. Use the [single integer gate and list axioms](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex#L91-L123).

**Theorem 1.** Every order passing the [test modulo four](four-at-two.md#a-test-modulo-four) admits a forcing gate of the form
$$
                  R=(w-3z,z),\qquad
               w=(1,1,2,2)^t,\quad z\in\mathcal O^4.            \tag{1}
$$
It forces the scalar rule on the order and on the field and the density-matrix rule on coordinate-root arrays. Consequently the only possible scalar minima are **three, four and six**, and all three occur.

* Failure of the test gives [exactly six](four-at-two.md#why-failure-forces-six).
* Passage gives **exactly four** if the discriminant is [divisible by two or three](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex#L268-L303) or [two splits completely](2026-12-26-split-two.md#the-result).
* When the discriminant is coprime to six and two does not split completely, the minimum is three or four. The [codifferent test](2026-12-26-three-orders.md#the-order-criterion) characterizes three. The search in that test still needs a stopping criterion for a negative answer. There are [infinite families attaining three](2026-12-26-difference-gates.md#the-criterion).

The difficulty in dimension four is the support of a short vector. Integral unimodular enlargement can give $(3,1,0,0)$ in place of the $w$ of (1). At an even discriminant the reflection used in dimension five can be half-integral on the column at the repeated root. We will control the isometry class **with the short vector marked**. The operation that allows this is a bilinear map between two different ternary spaces. It transports all the integral gate coefficients under a *common* quadratic torus. Joint equidistribution then places each of the two lattices in the desired class.

## One family of trace forms for all passing types

We give the details of the choices since we need control at five and at two additional split primes. Work in a power suborder $B=\mathbf Z[\beta]$ of $\mathcal O$, with
$$
          f(T)=T^3+aT^2+bT+c,\quad v=(1,\beta,\beta^2)^t,\quad
                          e=(1,0,0)^t.
$$
Here $b,c$ denote the actual coefficients. We use either of two cases.

1. If the discriminant is even, the [change of generator](five-or-six.md#choosing-the-order-and-a-trace-pairing) on passage gives $b\equiv2\bmod4$ and $c$ even. The same choice works in the two reduced types with a degree-one factor and a complementary étale quadratic algebra at two. In that product prescribe $\beta=(1,2t)$ modulo four, where the quadratic trace of $t$ is odd. Then $b=2\operatorname{Tr}(t)+4N(t)\bmod4$. This uses CRT or just lifting in $\mathcal O/4\mathcal O$. Such a $\beta$ is nonrational and hence cubic. We call this the repeated-root case for $B$.
2. If $\mathcal O/2\mathcal O=\mathbf F_8$, lift a root of $T^3+T+1$ by Hensel and choose $\beta$ equal to that lift modulo eight. Its powers form a basis at two and $f\equiv T^3+T+1\bmod8$. We call this the inert case.

For an element $\lambda=u_0+u_1\beta+u_2\beta^2$ of positive real sign set
$$
 \begin{split}
 g&=1/(\lambda f'(\beta)),\qquad C=\operatorname{Tr}(g vv^t),\\
 H&=C^{-1}=
 \begin{pmatrix}
 b u_0-c u_1 & a u_0-c u_2 &u_0\\
 a u_0-c u_2&u_0+a u_1-b u_2&u_1\\
 u_0&u_1&u_2
 \end{pmatrix},\\
 \ell&=N_{K/\mathbf Q}(\lambda),\qquad
 A=-\ell C_{00}=u_2(u_0+a u_1-b u_2)-u_1^2,\qquad R_0=\ell Ce .
 \end{split}                                                       \tag{2}
$$
The formula follows by [coefficient extraction and multiplication](five-or-six.md#the-inverse-trace-matrix). The matrix $H$ has signature $(2,1)$ and determinant $-\ell$. In particular $R_0$ is integral for $\lambda\in B$, $H R_0=\ell e$, and $e^tR_0=-A$.

We can take a **fixed** prime $\ell>11$, $\ell\equiv3\bmod8$, prime to the discriminant of $f$, and a sequence of such $\lambda\in B$ with
$$
 \begin{gathered}
 A\longrightarrow+\infty,\qquad A\equiv2\bmod8,\qquad
 A\equiv-1\bmod 5\cdot7\cdot11,\qquad
 \left(\frac A\ell\right)=1,\\
                  H\simeq\langle1,1,-\ell\rangle
                           \quad\text{over }\mathbf Q.             \tag{3}
 \end{gathered}
$$

Indeed, in the repeated-root case prescribe $\lambda^{-1}=r+2\beta^2\bmod8$ as [in the five-row proof](five-or-six.md#one-prime-of-degree-one), with $r$ odd chosen to make the norm three modulo eight. Then $A\equiv2\bmod8$, $H_{00}\equiv2\bmod4$, and $H$ diagonalizes over $\mathbf Z_2$ with all three units one modulo four by [the two overlapping supports](five-or-six.md#two-uses-of-the-hasse-invariant). In the inert case take $(u_0,u_1,u_2)=(3,2,6)\bmod8$. Formula (2) gives the same norm and $A$ congruences. The first two diagonal entries of $H$ are one modulo four with even pairing. Split them off successively. The last unit is also one modulo four by the determinant.

At $p=5,7,11$ prescribe $\lambda=t_p+\beta\bmod pB$ with $f(-t_p)\ne0\bmod p$. These are units and give $A=-1\bmod p$. At other odd primes dividing the power-order index prescribe a unit. Use the [ray class argument](five-or-six.md#one-prime-of-degree-one) with modulus $8\cdot5\cdot7\cdot11[\mathcal O_K:B]$ and the real place. This gives a positive generator $\alpha\in B$ of a degree-one prime of norm $\ell$ as required. Multiply by even powers of a positive unit of $B$ greater than one at $\sigma$ and one modulo $8\cdot5\cdot7\cdot11$ in $B$. The [complex rotation](2026-12-26-six-upper.md#a-trace-matrix-with-one-large-negative-value) gives the required subsequence with $A$ increasing to infinity.

At two the Hasse invariant of $H$ is positive by the diagonal units. It is positive at infinity and at all odd primes except possibly $\ell$, hence also at $\ell$ by reciprocity. This proves the last comparison in (3). At $\ell$ the unique degree-one pole of $C$ gives $\ell\nmid A$. Splitting off the first entry $-A/\ell$ leaves a unimodular plane of determinant class $1/A$, as in [the computation at the degree-one prime](five-or-six.md#two-uses-of-the-hasse-invariant). The Hasse invariant there gives the Legendre symbol in (3).

## A bilinear map of rank three

Put $N=10$, $D=N\ell$ and $U=\langle1,D,D\rangle$. Take a rational vector $\xi$ of squared length $A$ in $U$ and a lattice $\Lambda$ in the genus of its coordinate lattice $\Lambda_0=\mathbf Z^3$ containing $\xi$ primitively. Here the genus specifies an integral isometry at every prime.

Such data exist by (3). At $\ell$ and five take a square root in the first slot. At two use first coordinate two. Then $(A-4)/D$ is an odd unit one modulo four, hence a sum of two integral squares over $\mathbf Z_2$ by taking the even coordinate zero or two and lifting an odd square root. At every other odd prime the lattice is unimodular isotropic and represents $A$ primitively on a hyperbolic plane. Use Hasse–Minkowski to get a rational representation, then Witt extension locally to pull the standard lattices back to $\xi$. At almost all primes the standard lattice already works. Intersect at the finite places to get $\Lambda$.

Write $V=\mathbf Q^3$ with form $H$, and $l(v_0)=e^t v_0$ for $v_0\in V$. Use brackets for the pairing on $U$. Set
$$
        X_h=[\xi,h],\qquad q(h,k)=\frac{A[h,k]-X_h X_k}{D}.
$$
Define $T_h(v_0)$, bilinear in $h\in U$ and $v_0\in V$, by taking the quotient of $U\otimes V$ by the radical of the following symmetric pairing, with determinants on coordinate columns.
$$
 \begin{aligned}
 (T_h(v_0),T_k(v_1))={}&q(h,k)\,v_0^t H v_1
                 +[h,k]\,l(v_0)l(v_1)/N\\
                &+\det(\xi,h,k)\det(R_0,v_0,v_1).                 \tag{4}
 \end{aligned}
$$
Call the quotient $W$. This is a positive definite rational ternary space. The distinguished vector $Y=T_\xi(e)$ satisfies
$$
        T_\xi(v_0)=l(v_0)Y,\qquad (Y,Y)=A/N,\qquad
          (Y,T_h(v_0))=X_h l(v_0)/N.                             \tag{5}
$$

To verify the rank, split $U$ at $\xi$ and $V$ at $R_0$. The latter vector has squared length $-\ell A$ and its orthogonal plane is $\ker l$. On $\xi\otimes V$ we have exactly the line in (5). On $\xi^\perp\otimes R_0$ the two symmetric terms cancel. On the tensor product of the two positive planes the form is $A/D$ times
$$
         [h,k]\, (v_0^t H v_1)
            +\operatorname{area}(h,k)\operatorname{area}(v_0,v_1)
$$
for suitable orientations. Indeed the two area forms are $(D/\sqrt A)\det(\xi,h,k)$ and $\det(R_0,v_0,v_1)/\sqrt A$, by the two Gram determinants. In oriented orthonormal coordinates this last pairing is the real inner product of the complex numbers $h\overline{v_0}$ and $k\overline{v_1}$. Thus it contributes exactly two positive dimensions. The indicated summands are mutually orthogonal.

### The common rotation

Every rotation of $U$ fixing $\xi$ acts on the first factor of (4), hence induces a rotation of $W$ fixing $Y$. The map of the two stabilizer tori is an isomorphism over $\mathbf Q$. In the real coordinates just used it acts by the same rotation on the product $h\overline{v_0}$, with weight one. Both tori split over $F=\mathbf Q(\sqrt{-A})$, since their perpendicular binary planes have determinant class $A$ as also follows below. For an element of the first torus and its image in the second,
$$
                        T_{t h}(v_0)=t' T_h(v_0).                 \tag{6}
$$
The identity holds over every completion.

### The rational four-space

Adjoin a perpendicular vector $w$ of squared length $N$ to $W$. We claim $W\perp\mathbf Q w$ is rationally $I_4$. Choose a rational $h\in U$ of norm one with $X=X_h\ne0$ and $h$ not parallel to $\xi$. Such points are dense on the real unit ellipsoid by rational parametrization from the first coordinate vector. Then
$$
               n=q(h,h)=(A-X^2)/D
$$
is a positive sum of two rational squares, by resolving $\xi$ along $h$ and using a rational rotation carrying $h$ to the first coordinate. Write $Z(v_0)=T_h(v_0)+3l(v_0)w/N$. The Gram matrix of $w$ and the three columns of $Z$ by (4) is
$$
           J=\begin{pmatrix}N&3e^t\\3e&ee^t+nH\end{pmatrix},
                         \qquad \det J=n^2X^2 .                   \tag{7}
$$
Eliminating either block of $\left(\begin{smallmatrix}nH&e\\e^t&-N\end{smallmatrix}\right)$ gives
$$
           J\perp\langle-N\rangle
                   \simeq \langle N\rangle\perp nH
                                     \perp\langle X^2/(\ell n)\rangle .
$$
By (3) the last four dimensions on the right are $\langle n,n\rangle$ and a hyperbolic plane. Since both $n$ and $N$ are sums of two rational squares, the right side is $I_4\perp\langle-N\rangle$. Cancel the last line to prove the claim. In particular $W$ has determinant class $N$ and $Y^\perp$ in $W$ has determinant class $A$.

## Transporting integrality

Choose local isometries from $\Lambda_p$ to $\Lambda_{0,p}$. Let $h_0$ be the first coordinate in the chosen local frame. Locally generate a lattice by $w$ and all
$$
           T_h(v_0)+\frac{3h_0}{N}l(v_0)w,\qquad
             h\in\Lambda_p,\qquad v_0\in\mathbf Z_p^3 .          \tag{8}
$$
This lattice is integral. In the frame $A=[\xi,\xi]\equiv\xi_0^2\bmod D$ and $X_h\equiv \xi_0 h_0\bmod D$, so $q$ is integral. The determinant on $U$ in (4) is integral since a rational local isometry has determinant $\pm1$. The other determinant is integral by (2). Finally the numerator of the middle pairing after adjoining the $w$ terms is
$$
                          [h,k]+9h_0 k_0\equiv0\bmod N.
$$
This is the reason for using **all** of (4), even though only its diagonal in $h$ occurs in the gate.

Enlarge to a self-dual integral lattice $M_p$ in the rational four-space by the [integral enlargement argument](2026-12-26-six-upper.md#representing-the-gram-matrix). Explicitly, for the lattice $L$ just generated and a standard self-dual lattice $P$, $L+(L^\vee\cap P)$ is integral and self-dual, by taking the dual and using $L\subseteq L^\vee$. At almost all primes take the standard lattice. Intersect to get an integral unimodular lattice $M$ containing $w$. By the norm-one bound in dimension four it has an orthonormal basis.

For any finite adelic rotation $t$ about $\xi$, move $\Lambda$ by $t$ and $M$ by $t'$ in (6), extending $t'$ by the identity on $w$. Moving a lattice means moving its localizations and taking their rational intersection. Transport each frame as well. By (6) all the inclusions (8) persist for this new pair. We need just one pair satisfying
$$
 \begin{array}{ll}
   t\Lambda \simeq \Lambda_0, &
   (t'M,w)\simeq(\mathbf Z^4,(1,1,2,2)^t).
 \end{array}                                                      \tag{9}
$$
The second isometry includes the marked vector.

### The local class of the marked vector

Identify the rational four-space with $I_4$ taking $w$ to $w_0=(3,1,0,0)^t$. This is possible by Witt extension. Put $P_0=\mathbf Z^4$. Both the lattice $M$ and the target in (9), pulled back by any rational isometry respecting the marking, lie in the finite adelic $\mathrm{SO}(W)$-orbit of $P_0$. Indeed in any orthonormal basis a norm-ten vector is up to signs and permutation $w_0$ or $(1,1,2,2)^t$. These types are locally equivalent in every standard lattice. At primes other than three reflect in $(1,0,-1,-1)$ of norm three. At three choose the target $(1,2,1,2)^t$ and reflect in the difference $(2,-1,-1,-2)$ of norm ten. Both reflections send $w_0$ to the indicated target. Adjust determinant when needed by swapping two equal entries or negating a zero coordinate. Almost everywhere the lattices already agree.

## Hitting both classes at once

Use [Aka, Luethi, Michel and Wieser, *Simultaneous supersingular reductions of CM elliptic curves*, Theorem 1.8](https://arxiv.org/html/2005.01537#S1.SS3). For distinct rational quaternion algebras the theorem gives equidistribution of a diagonal packet from a common quadratic field in the product of the projective unit groups. One may shift the packet independently in each factor. It requires two fixed distinct odd primes splitting in the field, divergence of the least of the individual packet discriminants, and compact open levels with surjective unit reduced norms modulo squares. We verify the conditions, including the distinction between the discriminant of the field and those of the packets.

### The two groups and the fixed level

Take $\mathrm{SO}(U)$ and $\mathrm{SO}(W)$ in the fixed rational identifications above. For a diagonal ternary space $\langle1,d,d\rangle$ its even Clifford algebra is $(-d,-d)\simeq(-1,-d)$, and the projective unit group acts by rotations. Equivalently, conjugation on the pure quaternions has norm form $\langle1,d,d\rangle$, and the product of two reflections gives a rotation of reduced norm the product of the two squared lengths modulo squares. These descriptions agree by the reflection formula or Cartan–Dieudonné. In the second group $W$ has form $\langle N,1,1\rangle$, similar to $\langle1,N,N\rangle$ by scaling by $N$. Thus the algebras are $(-1,-N\ell)$ and $(-1,-N)$. The former ramifies at $\ell$ since $\ell\equiv3\bmod4$ and the latter splits there.

The tori of (6) come from embeddings of the same field $F$. In the quaternion model a nonzero axial vector generates the quadratic algebra of its centralizer, with square the negative of its pure quaternion norm. The two axial norms are $A$ and $N(A/N)=A$ in the models just given. The images of $F^\times/\mathbf Q^\times$ are the stabilizers, acting by the ratio of an element to its conjugate on the perpendicular plane. An isomorphism of one-dimensional tori, after identifying the fields, is either the identity or inversion. Composing the second embedding with conjugation if necessary realizes exactly (6). Both seven and eleven split by (3).

Use the finite adelic stabilizers of $\Lambda_0$ and $P_0$ in the two groups. Restrict each to even valuation of reduced norm at every finite prime. These are fixed compact open groups. Almost everywhere that valuation is automatically even. Over $\mathbf Z_p$ at odd $p$ the unimodular orthogonal group is generated by reflections in vectors of unit norm, by splitting off unit lines and using the sum or difference of vectors of equal unit norm. The norm maps of the restricted subgroups surject onto $\widehat{\mathbf Z}^{\times}/(\widehat{\mathbf Z}^{\times})^2$.

* In $U$ at odd primes use pairs of reflections in the last plane of norms $D$ times arbitrary units. The common factor cancels and a sum of two squares represents all units. At two pair the first vector with the sum of the first two, or of all three. The norms $1+D,1+2D$ give seven and five modulo eight.
* In $W$ at odd primes use the last two coordinates of $P_0$. At two pair the third vector with $(0,0,1,2)$ or $(1,-3,1,0)$. Their norms are five and eleven. All these reflections preserve $P_0$ and $w_0$. Scaling the form on $W$ makes no difference for products modulo squares.

### Discriminants after the two translations

In the first factor take a finite adelic isometry $g_1$ sending $\Lambda_0$ to $\Lambda$, in the second $g_2$ sending $P_0$ to $M$ and fixing $w$. In the first use determinant one by changing sign if necessary at individual primes. Take the identity at infinity in both.

Under the [definition of Einsiedler, Lindenstrauss, Michel and Venkatesh, §4.2, (12)](https://arxiv.org/pdf/0708.1113#page=15), a one-dimensional torus uses a generator $d$ of its Lie algebra in the tensor $d^{\otimes 2}/B(d,d)$ for the Killing form $B$. At each place apply the inverse translation in the adjoint representation and take the norm, then multiply over all places. For each of these fixed ternary groups, the Lie algebra is the standard rotation module by an invariant volume form. Its axis generates the Lie algebra line under this identification, and the Killing form is a fixed nonzero multiple of the ternary form. Use compatible norms on the tensor squares from $\Lambda_0$ and $P_0\cap W$. Fixed choices of norms and scalar factors affect the result by bounded factors only.

The vector $g_1^{-1}\xi$ is primitive at every finite prime by construction. For the second axis, at every $p\nmid N\ell$ use (8) with $v_0=e$. This puts $Y$ in $M_p$ by taking $h=\xi$ and subtracting the $w$ term. Moreover $X_h$ is a unit for some $h\in\Lambda_p$ by primitivity of $\xi$ and unimodularity. Equation (5) then shows that $Y$ pairs to a unit with a vector of $M_p$. Thus $g_2^{-1}Y$ is primitive there, even at primes dividing $A$ to high order.

At each such prime both normalized tensors have norm $|A|_p^{-1}$ up to fixed factors equal to one almost everywhere. At all remaining places a tensor has norm bounded below uniformly, since contraction with $B$ gives one, including after translation. The valuations of $A$ at $2,5,\ell$ are fixed. Each packet discriminant is therefore $\gg A$. No squarefree-value assertion about a unit sequence is necessary.

The equidistribution theorem now applies to the common torus translated by $(g_1,g_2)$. Take the test function to be the indicator of (9) in the product of adelic quotients. This condition is invariant under rational isometries on the left and the chosen levels on the right. It is open and closed, and the quotients are compact by definiteness. It has positive Haar measure by the local class calculation and the standard lattice in $U$. Hence for all sufficiently large indices some common rotation gives (9). The infinite component can be dropped since we test only the finite lattice classes.

## Recovering the four rows

Replace the lattices by the pair in (9). Take a vector $h$ corresponding to the first unit vector in a global standard frame of $t\Lambda$. In the transported local frames at two and five its first coordinate satisfies $h_0^2=1\bmod p$. Choose the global sign of $h$ to make $h_0=1\bmod5$. At two it is odd. Thus (8) gives
$$
            Z(v_0)=T_h(v_0)+3l(v_0)w/N\in t'M
                       \qquad(v_0\in\mathbf Z^3).
$$
Use the orthonormal basis in (9) to write $Z$ as an integral four-by-three matrix. In the global standard frame of $t\Lambda$, $\xi$ has coordinates $(X,U_1,U_2)$ with $X=X_h$, so
$$
              A=X^2+D n,\qquad n=U_1^2+U_2^2 .
$$
Here $n>0$ since $A$ is two modulo eight, and $X\ne0$ since $\ell\nmid A$. Also $X$ is even, $n$ odd and $n=1\bmod4$.

We have (7) exactly. Set $z=Zv$ for the power basis in (2). Then $w^t z=3$ and for distinct embeddings $s,t$,
$$
               s(z)^t t(z)=1+n\,s(v)^t H t(v)=1,
$$
since $H$ inverts $\sum_s s(g)s(v)s(v)^t$. Together with $w^tw=10$ these are the ordered-pair identities for (1). Each row is mixed. Indeed $z_i=w_i/3$ is impossible by integrality. A zero $z_i$ would give a nonzero integer of marked modulus at least one in the first column despite its other three nonzero entries.

The two rows with $w_i=1$ generate the unit ideal individually. We show the same for at least one of the last two rows. Only primes over two can matter, and it suffices to work in $B$ by lying over.

* In the repeated-root case, reduction at zero gives $r=Ze$ modulo two. Its lifted squared length is $1+nH_{00}=3\bmod4$. It has weight three, and $w^t r$ odd forces exactly one of the first two positions. Hence **both** last positions survive. If there is also a root one, use $d=(1,1,1)^t$. Then $d^t H d=1\bmod4$ by [the characteristic vector calculation](five-or-six.md#moving-the-support). Thus $Zd$ has weight two and exactly one of the first two positions. One last position survives at both roots.
* In the inert case, simultaneous vanishing of both last positions would give two zero rows of $Z$ modulo two since the powers of $\beta$ form a residue basis. But $e^t=w^t Z\bmod2$, so $Z^t Z-ee^t$ would have rank at most two there, contradicting $nH$ in (7).

We have three rows each of which survives at **every** prime. Thus no two selected rows can satisfy obstruction A of [the menu theorem](2026-12-26-all-menus.md#a-decision-procedure), and there are no pure returns for obstruction B. One can also use [the primitive-row criterion](2026-12-26-primitive-rows.md#a-test-on-the-coefficients) directly. Every entry contracts strictly at $\tau$ and therefore has real absolute value greater than one. In a row with $w_i=1$ the identity in (1) forces a negative coefficient. This proves Theorem 1. $\square$

The proof needs no numerical rate of equidistribution. On the passing side enumeration of $z\in\mathcal O^4$ with (1), the ordered-pair identities and three primitive rows terminates. The three-output search is a separate problem.

## An explicit inert example

For $f=T^3-2T^2-3T-1$ of discriminant $-23$ use
$$
 \lambda=137+456\beta+423\beta^2,\quad
 \ell=83,\quad A=1026=14^2+830,\qquad
 Z=\begin{pmatrix}5&15&13\\4&13&13\\-1&-6&-6\\-2&-8&-7\end{pmatrix}.
$$
The reduction $T^3+T+1$ is irreducible at two. With $h=(1,0,0)^t$ and $\xi=(14,1,0)^t$ these columns have (7) with $n=1$, and both last rows are primitive. The [checker](check_four_or_six.py) also gives the larger example in discriminant $-556$ with $\ell=43$, $\xi=(926,28,43)^t$ and $n=2633$. In both cases it recovers **all nine** columns of (8) in the standard integral lattice from their pairings with the four columns of (7). It checks the two norm identities in the cubic ring and a nontrivial rotation in (6). These individual examples need none of the extra residue prescriptions for the asymptotic theorem.
