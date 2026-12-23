# Pairwise form of the linear supersymmetric interaction

The linearized sixteen-charge equations on the configuration space of distinct particles have a strong consequence. Through momentum degree seven, a decaying homogeneous force reduces to a **sum over pairs**, up to a commutator with the free Hamiltonian. For this result the sixteen generators can act with arbitrary spin multiplicity. The sum concerns spatial dependence. Identification of the spin and momentum action on each pair requires cluster limits, which we specify below.

## 1. Statement

Take $n\ge2$ positive masses in nine transverse dimensions, with the total center removed, the Jacobi metric and the free charges of [the division theorem](BFSS-Many-Center-Division.md#theorem-1-division-on-the-punctured-configuration-space). Write $x_i$ for the individual positions, $c$ for orthonormal Jacobi coordinates, $b$ for minimum pair separation. The labeled space of distinct points is $\mathcal U$. Equations are local there and can be imposed before exchange. Use $p=-i\partial_c$, $a$ for the mean momentum and $q$ for transfer. Take smooth homogeneous coefficients on $\mathcal U$. The bounds below concern ordinary derivatives of every fixed finite order.

### Theorem 1. No irreducible dependence on three positions

Let $M$ have weight $w>d+1$, order at most $d\le7$, and satisfy
$$
 [D_v,M]+[A_v,h]=0,\qquad
 |\partial^\alpha M_l|\le C_\alpha b^{l-w-|\alpha|}
 \tag{1}
$$
for all sixteen labels, with differential $A_v$. Here $M_l$ is its Weyl symbol coefficient at order $l$. For each pair $i,j$ separate its center and the other particles to infinity along a ray of mutually distinct velocities, keeping the pair difference fixed. In a neighborhood of each fixed nonzero difference there are subsequential smooth limits of the coefficients, including all derivatives in all Jacobi variables. Every such limit has the same compatibility polynomials (3) below for that pair.

In particular, if $M^{ij}$ are the actual limits, independent of the other positions and of the chosen ray, then
$$
                    M=\sum_{i<j} M^{ij}+[h,B]
 \tag{2}
$$
on $\mathcal U$. Here $B$ has weight $w-2$, order at most $d-1$ and the [derivative bounds of the division theorem](BFSS-Many-Center-Division.md#theorem-1-division-on-the-punctured-configuration-space). It is unique in this class and skew-adjoint when $M$ is self-adjoint. More generally one may use pair representatives of weight $w$ with the same compatibility polynomials and the same bounds, even if only the limits of the polynomials are given.

Below degree four the sum can be taken zero. Through degree seven the result concerns a **linear** charge equation. A term containing a commutator of two earlier interactions need not obey (1).

## 2. Equations on the obstruction to division

For each $l$ use the coefficients of the following polynomial in two auxiliary vectors $u,v$:
$$
 F_l(c;u,v)=
 \left.M_l\big(c,(q\cdot u)v-(q\cdot v)u\big)\right|_{q=-i\partial_c}.
 \tag{3}
$$
Derivatives act on the coefficients of $M_l$. For $l=0$ use $F_0=M_0$. They are the compatibility polynomials of [the local division argument](BFSS-Many-Center-Division.md#3-turning-the-algebra-into-a-local-differential-identity). Each scalar component $f$ has degree $-w$ in position and
$$
                  |\partial^\alpha f|\le C_\alpha b^{-w-|\alpha|}.
 \tag{4}
$$
Use an arbitrary real Jacobi change and write $c_j$ for the nine-vector coordinates in this frame. For some integer $L\ge1$ the equations imply
$$
 \boxed{\displaystyle
        (\partial_{c_i}\cdot\partial_{c_j})^L f=0
                 \quad\text{for all }i,j .}
 \tag{5}
$$
Indeed take the polynomial matrix of [equation (9) of that argument](BFSS-Many-Center-Division.md#3-turning-the-algebra-into-a-local-differential-identity) at degree $d$. At any complex $q$ with $q_i\cdot q_j\ne0$ some real orthogonal combination of its columns has nonzero complex square, by polarization. The [degree along a ray](BFSS-Many-Center-Division.md#lemma-2-degree-along-a-ray-in-the-shell) is then at least eight for a nonzero intertwiner on generic rays in $q^\perp$. Hence the polynomial matrix has maximal rank there, with kernel the multiples of $a\cdot q$. The adjugate and ideal argument of the cited proof gives (5). More explicitly, off the maximal-minor zero set any row of (3) is in the row span. Multiplication by each maximal minor gives polynomial row dependence everywhere. A power of $q_i\cdot q_j$ lies in the ideal of the minors, since it vanishes on their common zeros. One can take a common power after any finite list of frame changes. Powers for the original frame also imply the equations in every new frame by the multinomial formula.

## 3. Isolated singularities with parameters

Fix a pair and use its normalized difference $y=\sqrt{\mu_{ij}}(x_i-x_j)$ as first Jacobi variable. Denote all the other Jacobi variables by $z$. Work near $y=0$ with no further coincidence, and let $z$ vary in a small open set of this face. For $f$ as in (4) and (5) there is an expansion
$$
       f(y,z)=\sum_{\beta} f_\beta(z) T_\beta(y)+f_{\rm sm}(y,z)
 \tag{6}
$$
on a punctured product neighborhood, where $f_{\rm sm}$ extends smoothly through $y=0$. The $T_\beta$ are a finite independent list of derivatives and linear combinations of derivatives of $|y|^{2L-9}$, taken off zero. We choose them homogeneous, independent modulo smooth extension. The following details also give uniform control of the coefficients.

Extend $f$ as a distribution in $y$, subtracting a Taylor polynomial of the test at zero of fixed degree greater than $w$ with a compact cutoff equal to one near zero. On compact subsets of the face this is smooth in $z$. To justify the latter without losing powers for parameter derivatives in (4), use $\Delta_{z_j}^L f=0$ and interior estimates on a fixed parameter neighborhood for each $y$. For example the sum of these powers is elliptic in the full $z$ variable, so every fixed parameter derivative has the original $C |y|^{-w}$ bound on smaller sets. For $n=2$ no parameters occur. Now $\Delta_y^L$ of the extension is supported at $y=0$, of bounded finite order, so is a sum of derivatives of $\delta_0$ with smooth coefficients. One can read them by testing against cutoff monomials. The extension, the order and the coefficient bounds can be chosen uniformly wherever all the other separations at $y=0$ are greater than a fixed positive constant. Indeed there one uses balls of a fixed radius and (4).

A fundamental solution of $\Delta_y^L$ in nine dimensions is a nonzero multiple of $|y|^{2L-9}$, by radial differentiation down to $|y|^{-7}$ and flux at zero. Subtract the corresponding derivatives of this fundamental solution. The remainder is polyharmonic throughout the ball, smooth jointly by interior regularity with parameters. For instance localize in $y$ and convolve the commutator source in an outer annulus with the fundamental solution, which is smooth for the relevant differences. The coefficients and their derivatives depend smoothly on $z$. This proves (6) after deleting any dependencies modulo smooth functions.

Here is the precise space of singular terms. For a polynomial $P$ in nine variables, the germ off zero of
$$
                P(\partial_y)|y|^{2L-9}
$$
extends smoothly across zero exactly when $(\xi\cdot\xi)^L$ divides $P(\xi)$. In one direction use the fundamental solution. In the other, subtract the smooth extension from the distributional derivative. The difference is supported at zero. Applying $\Delta_y^L$, the smooth contribution is zero by continuity from the punctured ball, while the point distribution contributes a multiple of $(\xi\cdot\xi)^L$ in the polynomial description of point distributions. This proves the criterion. Thus choose once and for all a homogeneous basis of representatives in the finite range of degrees modulo this ideal. In particular the coefficients of the singular part in (6) are unique and agree on overlaps. Their uniform bounds persist by fixed finite-dimensional linear algebra.

### Lemma 2. A collision coefficient cannot vary with the spectators

The $f_\beta$ are constant on the entire open face. A nonzero term in (6) has degree $-w$ in $y$.

**Proof.** Apply $(\partial_y\cdot\partial_{z_j})^L$ to (6) modulo smooth functions. In the polynomial description this gives
$$
           (\xi\cdot\partial_{z_j})^L
               \sum_\beta f_\beta(z) P_\beta(\xi)
                =0\pmod{(\xi\cdot\xi)^L}.
 \tag{7}
$$
This finite constant-coefficient system in $z$ has injective joint symbol at **every nonzero complex covector** $\zeta$. Choose a component $\zeta_j\ne0$. The linear polynomial $\xi\cdot\zeta_j$ is relatively prime to the irreducible rank-nine quadratic $\xi\cdot\xi$, even when $\zeta_j$ is null. Thus (7) is injective on the chosen span modulo that power. Use maximal column minors and the polynomial ideal argument again. A power of every pure parameter derivative annihilates every coefficient. They are locally polynomial, hence polynomial on the connected face, the complement of lower-dimensional linear collisions in the merged configuration space. The uniform bounds of Section 3 along all rays of distinct merged positions make these polynomials constant. Finally dilation and uniqueness of the singular part in (6) retain only degree $-w$. $\square$

## 4. Removing all pair singularities

For each pair subtract its constant singular part from $f$, as a function of that difference on all of $\mathcal U$. This removes every singularity at a *single* pair collision, since all other subtracted terms are smooth there. Each subtracted function satisfies (5) in all Jacobi frames, with the same power, by its one-variable polyharmonic equation. Its derivatives satisfy (4), by degree and smoothness off zero.

To see why multiple intersections create no additional freedom, fix the positions of all particles except the first, taking the fixed positions distinct. Translate the total center when needed. As a function of the moving position the remainder is now an **entire bounded polyharmonic function** on $\mathbb R^9$. Indeed (5) supplies its equation by taking the first Jacobi direction along this variation. Smoothness has just been proved at every possible collision of the moving point. Boundedness at infinity follows from (4) and the fixed other separations. The function is constant by Fourier transformation as a tempered distribution, since its transform is supported at the origin. Repeat for each moving particle. The remainder is constant on the whole distinct configuration space and has negative degree. It vanishes.

Consequently every obstruction (3) is exactly the sum of its pair terms. Its limit as all particles other than a fixed pair separate along distinct velocities is just that pair term, with all derivatives. The bounds in (1) give subsequential smooth limits of the coefficients on compact sets of the translated variables by diagonal extraction. They have precisely these limiting obstructions, since (3) is a constant-coefficient operation. If the limits themselves are independent of spectators and the ray, dilation, using the same limit with rescaled ray parameter, gives the indicated weights. Bounds by the appropriate powers of the pair separation follow immediately. Subtract the pair representatives in the theorem. Every polynomial (3) for the difference vanishes. Now [the ray integrals and uniqueness proof](BFSS-Many-Center-Division.md#4-integrating-the-equations-without-crossing-a-collision) apply at each $l$, with no degree restriction in that step. This proves (2). $\square$

The distinction between (5) for $i=j$ and for $i\ne j$ matters. A product of separate harmonic poles can pass the two pure tests. The mixed test sees a derivative of one pole times a derivative of the other. [Finite checks](checks/check_bfss_pair_locality.py) include this example and multiplication on truncated polynomial spaces modulo powers of the quadratic at null and non-null parameters.
