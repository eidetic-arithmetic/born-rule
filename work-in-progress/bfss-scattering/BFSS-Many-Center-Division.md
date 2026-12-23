# Sixteen supersymmetries and local forces at any number of centers

In a two-particle collision the sixteen charges act irreducibly on the relative spin space. That argument ceases to work as soon as three particles can separate. Here we prove a local replacement. It needs no condition at a collision diagonal and permits an arbitrary multiplicity of spin states. There is a sharp change at momentum degree **four**. Its location depends on the rank at *complex* momentum transfer.

## 1. The division theorem

Use $r$ orthonormal Jacobi vectors, $x\in Z=\mathbb R^{9r}$, $r\ge1$, and a complex module of the relative Clifford generators. Auxiliary finite multiplicity is allowed. Put $p=-i\partial_x$ and
$$
 W_p v=(\gamma(p_j)v)_{j=1}^r,\qquad
 D_v(p)=\theta(W_p v),\qquad
 h=p^2/2,\qquad
 \{\theta(u),\theta(w)\}=u^t w .
$$
Here $\gamma_i$ are the real symmetric sixteen-dimensional Euclidean gamma matrices in nine dimensions. These are the [relative particle charges](BFSS-Particle-Space.md#5-matrix-valued-two-particle-partial-waves). We use complex bilinear extension throughout the symbol argument. Work on an open cone in $Z$, for example the complement of every pair coincidence. A differential operator of weight $w$ has smooth coefficients homogeneous of degree $l-w$ at derivative order $l$, equivalently in Weyl ordering.

### Theorem 1. Division on the punctured configuration space

Let $M$ be a differential operator of order at most $d\le3$, of real weight $w>d+1$. Suppose there exist differential operators $A_v$ for the sixteen labels such that
$$
 [D_v,M]+[A_v,h]=0
 \tag{1}
$$
throughout the cone. Then there is a **unique** differential operator $B$ of weight $w-2$ and order at most $d-1$ such that
$$
                         M=[h,B] .
 \tag{2}
$$
At $d=0$ this means $M=0$. The division is equivariant. If $M$ is formally self-adjoint, $B$ is skew-adjoint. If in addition $M=\{D_v,A_v\}$ for unit $v$ and each $A_v$ has strictly negative coefficient homogeneities, then $A_v=[D_v,B]$.

Suppose the cone is the complement of finitely many linear collision subspaces, with minimum Euclidean distance $b(x)$ to them. Write $M_l$ for its coefficient in Weyl ordering. If
$$
 |\partial^\alpha M_l|\le C_\alpha b^{l-w-|\alpha|},
 \quad\text{then}\quad
 |\partial^\alpha B_j|\le C'_\alpha b^{j+2-w-|\alpha|}.
 \tag{3}
$$
Bounds at all finite derivative orders suffice. Estimates local to a compact set of directions inside an arbitrary cone also hold by homogeneity.

For example (2) removes a first correction to a free effective Hamiltonian by a change of lift. All of (1) may hold just where the particles are distinct. We do not have to decide what contact distributions its terms would produce upon extension across the diagonals.

## 2. Mean momentum and the rank of a skew matrix

For two momenta use mean $a$ and transfer $q$, so the outgoing and incoming arguments are $a+q/2,a-q/2$. Temporarily these are complex vectors. On the **space of matrices** define odd operators by
$$
 C_v X=\theta(W_a v)X-(-1)^{|X|}X\theta(W_a v),\qquad
 E_v X=\tfrac12\big(\theta(W_q v)X+(-1)^{|X|}X\theta(W_q v)\big).
 \tag{4}
$$
Grade matrices by the Clifford volume, grading a multiplicity space trivially. In the even sector $C_v+E_v$ is exactly the left-minus-right action for the two momenta. The odd sector of an *ordinary* intertwiner can first be multiplied on the right by the Clifford volume to change the right sign in (4), or equivalently one can use the parity shift of the entire matrix space for that sector. Split the ordinary equation by parity. In the shifted convention the same anticommutation calculations hold. In both conventions
$$
 \{C_v,C_u\}=\{E_v,E_u\}=0,\qquad
 \{C_v,E_u\}= v^t K u,\qquad
 K=W_a^t W_q=\sum_j\gamma(a_j)\gamma(q_j).
 \tag{5}
$$
On $a\cdot q=0$ the matrix $K$ is skew. The vanishing self-anticommutators use $W_a^tW_a=a^2 I$ and likewise for $q$.

### Lemma 2. Degree along a ray in the shell

Fix $q$ and $a$ with $q\cdot a=0$. If $K$ has rank $2s$ then a nonzero polynomial $X(t)$ intertwining every charge at $ta\pm q/2$ has degree at least $s$.

**Proof.** Restrict $v$ to a $2s$-plane on which $K$ is nonsingular. The $E_i$ and the linear combinations of the $C_i$ dual to them give exterior creation and contraction operators in $2s$ variables, with multiplicity. Indeed the common contraction kernel generates the space by products of creations, using $1=\iota_i E_i+E_i\iota_i$ and the relations for distinct indices. Independence follows by applying contractions in descending total degree. In these coordinates $E_i$ is exterior multiplication by the $i$th basis vector and $C_i=\sum_j K_{ij}\iota_j$. Put
$$
 P=\tfrac12\sum_{ij}K_{ij}\iota_i\iota_j .
$$
Then $[P,E_i]=-C_i$ and $[P,C_i]=0$. The equations $(E_i+t C_i)X(t)=0$ imply
$$
 X(t)=\exp(-tP)\,(\mathrm{vol}\otimes f(t))
 \tag{6}
$$
with polynomial $f$, since multiplication by $\exp(tP)$ is polynomial and the simultaneous creation kernel is the top exterior power. The degree-zero exterior component is a nonzero constant times $t^s f(t)$. Indeed $P^s$ contracts the top power by $s!$ times the Pfaffian up to sign. This proves the bound also with arbitrary multiplicity. $\square$

At any **nonzero complex** $q$, choose $j$ with $q_j\ne0$ and $a$ supported there with $a_j\cdot q_j=0$, $a_j^2\ne0$. The rank of $K$ is sixteen if $q_j^2\ne0$ and eight otherwise. For the latter, $\gamma(q_j)^2=0$ and the anticommutator with a dual vector is invertible, so its image equals its kernel. The lower rank bound eight thus holds on a Zariski open dense set of $a\in q^\perp$ for every $q\ne0$. For real nonzero $q$ the generic bound is sixteen.

It follows that a matrix polynomial of degree at most three in $a$ which intertwines on $a\cdot q=0$ is divisible there as an ambient polynomial by $a\cdot q$, for every fixed $q\ne0$. Indeed it vanishes on every generic ray by the lemma. For degree four or five, failure of divisibility requires
$$
                q_j=z_j n,\qquad n\ne0,\quad n^2=0 .
 \tag{7}
$$
To see the stronger assertion, orthogonally mix the Jacobi indices first. A nonisotropic linear combination suffices for rank sixteen. If all combinations are null and two components are independent, call them $n_1,n_2$ after reordering. They are mutually orthogonal. Choose null duals $m_1,m_2$ with $m_i\cdot n_j=\delta_{ij}$ and $m_1\cdot m_2=0$, obtained by subtracting half their Gram matrix times the $n_j$ from any duals. For $a_1=m_1,a_2=-m_2$ the matrix is
$2(N_1-N_2)$ with $N_i=\gamma(m_i)\gamma(n_i)/2$ the commuting number projections. Its rank is eight, on the two mixed occupation spaces. Now take $a_1=m_1+n_2$ without changing $a_2$. This adds $\gamma(n_2)\gamma(n_1)$, an isomorphism from the twice occupied space to the vacuum space, zero on the other spaces. All four occupation spaces have dimension four by the creation and contraction relations. The rank has increased to twelve, sufficient through degree five. Conversely at (7) every such $K$ factors through $\gamma(n)$, so the rank argument cannot exclude degree four. The usual two-center force has just this transfer locus.

## 3. Turning the algebra into a local differential identity

Use the Weyl symbol $M(x,a)=\sum_l M_l(x,a)$ with the second argument homogeneous of degree $l$ in each term. Write $\partial_p=-i\partial_x$ in this paragraph. All transfer polynomials will act via $q=\partial_p$. A Weyl commutator with $h$ is exactly multiplication by $a\cdot q$, and the left and right actions of $D_v$ use $a\pm q/2$. This is a constant-coefficient differential identity, as can be checked on exponential coefficients of any real frequency.

For a polynomial $F_l(a)$ of degree $l$ homogeneous in $a$ let $\mathcal C_l(q) F_l$ denote its values
$$
          F_l\big((q\cdot u)v-(q\cdot v)u\big)
 \tag{8}
$$
as a polynomial in auxiliary vectors $u,v$. Keep all coefficients of this polynomial. At $l=0$ use identity. At fixed $q\ne0$ the arguments in (8) exhaust $q^\perp$, even for null $q$, by taking $q\cdot u=1$ and $v\in q^\perp$. Use $\mathcal C$ for the direct sum over degrees.

On the finite coefficient space of matrix polynomials of degree at most $d$, form the polynomial matrix
$$
 \mathcal L(q)F=\left(\mathcal C(q)
  [D_v(a+q/2)F-FD_v(a-q/2)]\right)_v ,
 \tag{9}
$$
taking the sixteen basis values and degrees through $d+1$. Then $\mathcal L(\partial_p)M=0$ by (1), including when $A_v$ has higher order. At every nonzero complex $q$ the kernel of (9) is **exactly** the polynomials divisible by $a\cdot q$, by Lemma 2. The converse is immediate. Thus $\mathcal L$ has constant rank $m$ there and $\mathcal C$ vanishes on its kernel.

We give the local implication explicitly. For every $m$-minor $g$ of $\mathcal L$, every row of $g\mathcal C$ is a polynomial combination of rows of $\mathcal L$. Use the $m$ chosen columns to solve for row coefficients by the adjugate, and row dependence at $g\ne0$ gives equality in all other columns. The resulting polynomial identity extends everywhere. The nonzero minors have no common zero except possibly $0$ in complex affine space. By the polynomial Nullstellensatz, a power of each coordinate belongs to their ideal. Thus sufficiently high pure derivatives in every coordinate annihilate $\mathcal C(\partial_p)M$. This makes it locally polynomial, and each entry of (8) applied to $M_l$ is homogeneous of degree $-w<0$. Consequently
$$
                    \mathcal C_l(-i\partial_x)M_l=0
                      \quad\text{on the cone, for every }l.
 \tag{10}
$$
This proof applies on arbitrarily small conic patches. The complex rank estimate is essential. Real nonzero frequencies alone would leave room for harmonic functions with singularities outside the patch.

## 4. Integrating the equations without crossing a collision

At $l=0$, (10) already gives $M_0=0$. Fix $l>0$ and a real unit direction $e$ in the cone. Locally in a smaller cone about $e$, all rays $x+s e$, $s\ge0$, remain in the original cone and escape radially. Write $a=t e+z$ with $z\perp e$. Solve $a\cdot\partial_x B=i M_l$ by successive division in $t$. If $i M_l=\sum_{j=0}^l t^{l-j} F_j(x,z)$, put $G_{-1}=0$ and
$$
 G_j(x,z)=-\int_0^\infty
       \big(F_j-z\cdot\partial_x G_{j-1}\big)(x+s e,z)\,ds,
 \quad 0\le j<l.
 \tag{11}
$$
All integrals with derivatives converge since $w-l>1$. They are homogeneous of degree $l+1-w$ in $x$. For $B=\sum_{j=0}^{l-1}t^{l-1-j}G_j$ the only residual is independent of $t$. It still satisfies (10) because the compatibility polynomial kills $a\cdot q$. Taking $u=e,v=z$ in (8) gives the $l$th $e$-directional derivative of that residual equal to zero. The residual tends to zero at the end of the ray, so vanishes.

Local solutions of this homogeneity agree. Indeed a solution of $a\cdot\partial_x B=0$ of degree $l-1$ in $a$ is locally polynomial in $x$ of degree at most $l-1$. Its Taylor coefficient of degree $l$ about any point, written as $P(y,a)$, satisfies $E P=0$ with $E=a\cdot\partial_y$. In the factorial monomial inner product $E^*=y\cdot\partial_a$ and $[E,E^*]=a\cdot\partial_a-y\cdot\partial_y$ acts on $P$ by $-1$. Pairing with $P$ forces it to vanish. Negative homogeneity now proves uniqueness, hence gluing, equivariance and the adjoint assertion.

To see (3), the rays in (11) can be taken with
$$
                  b(x+s e)\ge c\,(b(x)+s).
$$
In each orthogonal complement to a collision subspace choose the projection of $e$ bounded away from zero and its direction bounded away from the negative of the projected direction of $x$. For codimension at least two this is possible uniformly over any finite list by deleting small spherical neighborhoods of sets of measure zero. For hyperplanes first work in a fixed chamber and take $e$ in that chamber. There are finitely many chambers, each with positive spherical measure, so the other restrictions can still be imposed uniformly. These inequalities persist on a neighborhood of $x$ and all the forward rays there. Apply (11) and induction using one extra derivative at each step. The solutions agree with those already constructed, by uniqueness on the open conical region of these rays. This proves (3).

Finally $\{D_v,A_v-[D_v,B]\}=0$ under the last hypothesis of the theorem. The difference commutes with $h$, so each Weyl coefficient solves the same homogeneous polynomial equation used in the uniqueness proof. The coefficient homogeneities in $[D_v,B]$ are strictly negative, and thus the difference vanishes. $\square$

## 5. A consequence for the first allowed force

Take $d=4$ or $5$, $w>d+1$, retaining (1). The same maximal-minor argument now gives a differential restriction on each obstruction $\mathcal C_l(-i\partial_x)M_l$. At fixed transfer off (7) the rank is still maximal, and this maximal rank cannot increase anywhere since all multiples of $a\cdot q$ are in the kernel. Hence a sufficiently high power of **each** of
$$
          q_i\cdot q_j,\qquad
          q_{i\alpha}q_{j\beta}-q_{i\beta}q_{j\alpha}
 \tag{12}
$$
annihilates the obstruction when $q=-i\partial_x$. Indeed these polynomials vanish on the common zero set of the maximal minors. In particular the obstructions are polyharmonic in every Jacobi variable and obey mixed differential equations as well. This conclusion concerns the smooth configuration space. It makes no assertion of unique extension as a distribution across the collisions.

[Finite checks](checks/check_bfss_many_center_division.py) exercise complex transfers, the rank increase at a two-dimensional null plane, the degree obstruction, and compatibility with the ray integrals.
