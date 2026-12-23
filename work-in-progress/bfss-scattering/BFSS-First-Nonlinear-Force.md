# The first nonlinear exterior force in BFSS matrix theory

Take the physical relative model at any finite size. At weight twenty a product of earlier interactions enters the sixteen charge equations for the first time. This inhomogeneous equation still determines the answer up to change of lift. It leaves **no free three-body coefficient**. We also show by an explicit double transfer calculation that a connected correction is necessary in a stated convention for the two-body vertices.

## 1. The first nonlinear equation

Use the [exterior lift for separated particles](BFSS-Separated-Forces.md#theorem-1-the-whole-force-before-the-first-nonlinear-charge-equation) constructed from the physical charges of [OpenAI, Proposition 2.1 and Section 4.2](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). Use Weyl ordering on the relative centers, and work on the open set of distinct positions. Fix the choices of the two-body weight-eleven $V$ and weight-ten $B_v$, writing the same letters for the sums over all unordered pairs. Denote weight twenty of the effective Hamiltonian by $F$, weight nineteen of the effective charge by $C_v$, and the free operators by $h,D_v$. Then
$$
 \begin{split}
 [D_v,F]+[C_v,h]&=-[B_v,V],\\
 \{D_v,C_v\}&=F-B_v^2\qquad(|v|=1).
 \end{split}
 \tag{1}
$$
These follow from $[A_v,K]=0$ and $A_v^2=K$. The order of $F$ is at most seven. Its coefficient of derivative order $l$ obeys
$$
                 |\partial^\alpha F_l|\le C_\alpha b^{l-20-|\alpha|},
 \tag{2}
$$
where $b$ is minimum separation. The effective charge coefficients obey the corresponding estimate with weight nineteen. We work in these bounds with strictly negative coefficient degrees for the charges. Declare
$$
     (F,C_v)\ \sim\ (F+[h,X],C_v+[D_v,X])
 \tag{3}
$$
for skew-adjoint $X$ of weight eighteen and order at most six with the corresponding bounds. This is precisely the freedom of composing the lift on the right by $\exp X$ at this order.

### Theorem 1. Uniqueness and number of participating particles

For rotation, parity and exchange equivariant self-adjoint coefficients satisfying (1), (2), require the limit with just one pair at finite separation to be a two-body operator tensored with identity on the spectators, for the Hamiltonian correction. The charge limit is understood with the graded convention. The physical lift has these properties. Then:

1. The first line of (1) alone determines $(F,C_v)$ up to (3). In particular one need not supply the value of the two-color weight-twenty interaction. The coefficient $B_v$ on the right is itself fixed by $V$.
2. One can choose representatives of the physical Hamiltonian coefficient at all sizes in the form
$$
 \boxed{\displaystyle
       F^{(N)}\ \sim\ \sum_{i<j} F^{(2)}_{ij}
                    +\sum_{i<j<k} W_{ijk},
 \quad W_{123}=F^{(3)}-\sum_{i<j\le3}F^{(2)}_{ij}.}
 \tag{4}
$$
The same formula holds for the charge with the same change of lift. Thus no independent interaction involving four or more positions occurs at this weight.
3. In the explicit pair convention of Section 4, $W_{123}$ cannot be removed by (3). The test uses the open set where all three particles are distinct and is insensitive to distributions placed at pair coincidences.

This is a statement about the first nonlinear exterior coefficients. The last part fixes the lower-order convention, since a change at weight nine in the lift can redistribute the weight-twenty terms.

## 2. Proof of uniqueness and decomposition

Suppose first that two solutions have the same $V$. The lower relation $[D_v,V]+[B_v,h]=0$ determines $B_v$. The difference commutes with $h$, hence its Weyl coefficients are polynomial by the [Killing tensor argument](BFSS-Many-Center-Division.md#4-integrating-the-equations-without-crossing-a-collision), and their degrees are negative. Apply the same reasoning to the difference of $C_v$ once the difference of $F$ has been removed. To remove that difference, observe that it satisfies the homogeneous linear charge equation. Apply [pair locality through order seven](BFSS-Pair-Locality.md#theorem-1-no-irreducible-dependence-on-three-positions) using (2). Each isolated pair difference satisfies the homogeneous equation on its two-color relative space. Its order is at most seven and its weight satisfies $20-9+2>7$, so it too is a commutator by [the two-color null-transfer criterion](BFSS-Separated-Forces.md#3-the-two-color-exclusions-at-weights-fourteen-and-seventeen). Combining the quotients gives (3). Self-adjointness permits skew quotients, which can be chosen equivariantly. This proves the first assertion. The [one finite pair limit](BFSS-Separated-Forces.md#4-the-limit-with-just-one-pair-at-finite-separation) verifies the physical hypothesis at weight twenty as well, since each change of lift there has its isolated two-color limit.

At size three subtract the three pair equations from (1). The connected term solves
$$
 [D_v,W_{123}]+[C^{\rm conn}_v,h]
    =-\sum_{e\ne f}[B_{v,e},V_f] ,
 \tag{5}
$$
where $e,f$ are ordered distinct edges of the triangle. The connected coefficients go to zero with just one pair at finite separation. At size $N$, commutators of disjoint edges vanish since they use orthogonal relative variables and $V$ is even. Each remaining ordered pair of distinct edges occurs in precisely one triangle. Thus the right side of (4), and its charge version, reproduce the first line of (1). The square relation holds as well since odd charges of disjoint pairs anticommute. Each term meets the bounds with the minimum over all particles, and in the one-pair limit only that pair survives. Uniqueness proves (4).

## 3. Computing the lower charge from a transfer numerator

On one pair use momenta $p'=a+r/2,p=a-r/2$, and write
$$
         V(p',p)=P(a,r)/r^2,\qquad g=-1/(256\pi^5(\sqrt2)^3).
$$
The notation for $P$ uses mean and transfer arguments in this paper. By [the two-color residue](BFSS-Transfer-Residue.md#theorem-1-removal-of-extra-transfer-denominators) the polynomial $P$ has degree four and obeys, on $a\cdot r=r^2=0$, $a^2\ne0$,
$$
         P=g(a^2)^2 L\left(p'/\sqrt{a^2}\right)
                         L\left(p/\sqrt{a^2}\right)^* .
 \tag{6}
$$
Here the inverse spin lift is continued polynomially on the unit quadric. The residue proof on the two quadrics gives the identity also when both vectors are complex. Equivalently extend first with a real unit input, then use complex rotations of the input and covariance. By the incidence prime ideal of [the same calculation](BFSS-Transfer-Residue.md#3-extending-from-perpendicular-pairs) there are degree-three matrix polynomials $R_v,S_v$ with
$$
 D_v(p')P-PD_v(p)=(a\cdot r)R_v+r^2 S_v .
 \tag{7}
$$
Indeed the left side vanishes on the dense nonsingular part of the indicated variety. Thus one may use
$$
                         B_v(p',p)=R_v(a,r)/r^2
 \tag{8}
$$
on the punctured position space. It solves the lower commutator equation since $h(p')-h(p)=a\cdot r$ and a polynomial in transfer is a contact distribution. It has strictly negative homogeneous degrees. Uniqueness proves (8) independently of the polynomial division. In particular $R_v$ on $r^2=0$ can be found by division by $a\cdot r$ without specifying the remainder in (7).

## 4. Fixing a pair convention

Choose a common oriented transverse two-plane and the [eight-mode Clifford polarization](BFSS-Einstein-Tree.md#3-the-spin-matrix-fixed-by-one-einstein-element) it defines. Use the same polarization on all Jacobi factors. The vacuum is a circular graviton of extreme plane weight. Restrict the momenta for the test to the seven-dimensional orthogonal complement of the plane. In this subspace $\gamma(p)$ commutes with the plane complex structure. Write $\gamma(p)$ also for its action on the complex eight-dimensional creation space, extending the momentum complex linearly. In the following formulas choose charge labels so that $D_v(p)$ on the vacuum creates $\gamma(p)v$, absorbing the fixed nonzero normalization in $v$.

Use this off-energy-shell convention on the zero- and one-excitation blocks of the *relative pair*:
$$
          P_0=g(a^2)^2,\qquad P_1=g a^2\gamma(p')\gamma(p).
 \tag{9}
$$
The one-excitation block is the indicated block on the relative mode. All other Jacobi directions are spectators and have the $P_0$ action when the pair is in its vacuum. Formula (9) agrees with (6) since the lift fixes the vacuum and acts on the creation space by the generator rotation. The restricted equalities can be imposed by a genuine change of lift. The difference of the desired and actual blocks belongs to $(a\cdot r,r^2)$ in the seven-dimensional momentum space by the same prime ideal argument. Extend its degree-two polynomial quotients by orthogonal projection onto that space and by the fixed spin projections. Retain ordinary parity, pair exchange and formal self-adjointness by symmetrization, which preserves (9) since the specified differences have these symmetries. The multiple of $r^2$ is contact after division. The other change has kernel $(a\cdot r)X(a,r)/r^2$ and is generated by a skew quotient at weight nine. Both blocks retain the common plane action, so there is no coupling to other excitation numbers at the restricted momenta. This convention singles out a plane only in the choice of lift. Apply it by the sum of the pair generators at all sizes. The conjugation also transforms $F,C_v$; it preserves their order bounds because the generators have order at most two here and weight nine. In particular it preserves the equations for the connected difference. If desired, uniqueness in this convention follows by first undoing that common conjugation.

On $r^2=0$ the vacuum-to-one block of (7) now gives
$$
             R_v |0\rangle=g a^2\gamma(p')v
 \tag{10}
$$
in the relative creation direction. Indeed $p^2=a^2-a\cdot r$ there. First divide for $a\cdot r\ne0$ and use polynomial continuation. The spectator part of the free charge cancels out because its momentum is unchanged.

## 5. A double transfer test for a commutator

Use three labeled particles of equal mass. In the color plane of sum zero put
$$
             u_1=(e_1-e_3)/\sqrt2,\qquad u_2=(e_2-e_3)/\sqrt2 .
$$
These two directions have unit length and $u_1\cdot u_2=1/2$. Write
$$
            q=u_1\otimes r_1+u_2\otimes r_2,\qquad
            Q_1=r_1^2,\quad Q_2=r_2^2,\quad Q_3=(r_1+r_2)^2 .
 \tag{11}
$$
We use total incoming momentum $p$ in the relative space, so on shell $(p+q/2)\cdot q=0$. Momentum kernels of products on distinct edges have denominator $Q_i Q_j$ for some $i\ne j$. For example, the ordered product of the $13$ and $23$ kernels fixes the two transfers uniquely. The Jacobian is $(1-(u_1\cdot u_2)^2)^{-9/2}$, independent of order. Both pair factors act by the relative formula in their own direction, with identity on the remaining spin, using graded signs. The other two choices of edges use the other two denominator pairs by the same change of coordinates. All products are well defined as distributions with independent position differences for distinct edges. One can use the locally integrable momentum denominators with polynomial numerators. Differentiation or composition in the physical differential expression can then be interpreted by the product rule, including distributions at collisions.

Suppose a sum $S$ of such products is $[h,X]$ on the distinct set, for a differential operator $X$ there. Then the coefficient of $1/(Q_1 Q_2)$, restricted to
$$
          Q_1=Q_2=0,\qquad Q_3\ne0,\qquad (p+q/2)\cdot q=0 ,
 \tag{12}
$$
must be zero. We justify the complex test in the presence of possible **contact terms**. Take the compatibility polynomials (3) of [pair locality](BFSS-Pair-Locality.md#2-equations-on-the-obstruction-to-division) in the mean momentum, for the full distributional extension of $S$. Each is supported on the three collision subspaces. Multiplication by a sufficiently high common power $m$ of the product
$$
          (\lambda_1\cdot y_{13})(\lambda_2\cdot y_{23})
                       (\lambda_3\cdot y_{12})
$$
kills it for arbitrary real $\lambda_i$, by finite distributional order and vanishing of the required jets on the support. For example one can cut away a shrinking neighborhood of that union and estimate the error by strictly more vanishing orders than the order of the distribution on each compact test. A common order is available from temperedness.

Since $q\cdot c=r_1\cdot y_{13}+r_2\cdot y_{23}$, in Fourier variables the resulting identity differentiates a rational function by
$$
      (\lambda_1\cdot\partial_{r_1})^m
      (\lambda_2\cdot\partial_{r_2})^m
      (\lambda_3\cdot(\partial_{r_1}-\partial_{r_2}))^m .
$$
It holds away from the real poles, hence as a rational identity over the complex numbers. Near the nonzero null vectors in (12) use $Q_1,Q_2$ as two local coordinates. Only the double denominator under test can contribute to a Laurent term of orders $1+2m,1+m$ in these two variables. In that coefficient all derivatives hit denominators and every mixed-direction derivative hits $Q_1$. The multiplier of the original restricted numerator is a nonzero constant times
$$
        (\lambda_1\cdot r_1)^{m}(\lambda_2\cdot r_2)^m
                      (\lambda_3\cdot r_1)^m .
$$
Choose generic $\lambda_i$. Thus the numerator vanishes after every compatibility substitution in mean momentum. These substitutions exhaust the shell, which proves the test.

## 6. The nonzero source

In (5) take the two edges labeled by $u_1,u_2$ and suppress the common positive Jacobian. Set $p_i=u_i^t p$. A prime on a vertex here means that the other edge has already acted. Its incoming pair momentum is accordingly $p_i+r_j/2$. The coefficient tested in Section 5 for $\sum_{e\ne f}[B_{v,e},V_f]$ is
$$
                  R'_2 P_1-P'_2 R_1+R'_1 P_2-P'_1 R_2 ,
 \tag{13}
$$
where subscripts now label edges and all charge numerators use the same $v$. Take two null $r_i$ in the seven-plane with $r_1\cdot r_2\ne0$, and choose
$$
                         p_1=-r_2/2,\qquad p_2=0 .
 \tag{14}
$$
These prescribe a unique relative $p$ since $u_1,u_2$ are independent. We have $p\cdot q=-r_1\cdot r_2/2$ and $q^2=r_1\cdot r_2$, so the shell condition holds. Write $s=r_1\cdot r_2/2$. The squared mean momenta on the first edge, the second edge and the second edge after the first are respectively $-s,0,s$.

Apply (13) to the common vacuum. Both $P_2$ and $R_2$ give zero, and $R'_2 P_1$ is in the $u_2$ creation direction. The one-excitation action of $P'_2$ is its vacuum scalar on the orthogonal complement of $u_2$, with its correction in direction $u_2$ only. Thus the coefficient of $u_1$ in the **independent** basis $u_1,u_2$ is
$$
                     \boxed{\displaystyle
         g^2 s^3\,\gamma(r_1-r_2/2)v .}
 \tag{15}
$$
The matrix is invertible since $(r_1-r_2/2)^2=-2s\ne0$. The source therefore fails the commutator test. If $W_{123}$ could be removed by (3), the left side of (5) would be a commutator with $h$ because $[D_v,h]=0$. This contradiction proves the last assertion of Theorem 1. $\square$

The test detects the need for a connected term in the local Hamiltonian in the specified convention. It uses a polynomial continuation of a differential equation. It does not require complex asymptotic particle states, and it does not by itself evaluate the three-particle collision operator.

[Checks](checks/check_bfss_first_nonlinear_force.py) implement the creation-space calculation on complex transfers in several frames, verify the shell, the full one-excitation action and its projection to the nonorthogonal directions, and count the edge sources in the decomposition.
