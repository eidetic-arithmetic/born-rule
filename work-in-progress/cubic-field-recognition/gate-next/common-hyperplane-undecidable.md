# Undecidability on a common moving hyperplane

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [The list criterion](nonquadratic-images.md#an-exact-criterion-with-one-nonperiodic-hyperplane) · [The parity reduction](odd-relations.md#an-undecidable-parity-of-products) · [Finite checks](check_common_hyperplane.py)

## Result

Use the [paired list gate with an external pure return](odd-relations.md#one-variable-matrix). **Existence of a probability law on all lists is co-recursively-enumerable complete even when all mixed maps have the same hyperplane image and the same kernel.** More precisely one can fix all the following data.

* The algebra is $M_5(K)$ over one fixed number field $K$ of degree 280. The labels form a full lattice of **1,400 integer counters**. Hyperplane and line dimensions are over $K$.
* The return is a hyperbolic lattice automorphism. The common image $W$ has infinite orbit, and its translates have normals spanning the entire dual. Each contact $W\cap U^{-k}W$, $k\ne0$, has dimension three.
* The common mixed kernel is a line complementary to $W$. All mixed maps have **the same image even on the integer lattice** and induce lattice automorphisms on the image. The list length is fixed. Only 15 distinct mixed matrices need vary, allowing repeated letters.
* At every contracting place the relative transformations on $W$ are isometries. No finite place passes, and the infinite-place spectral radii are separated from one by uniform gaps.

There are either no laws or multiple laws. The same reduction proves undecidability of the existence of a nonzero nonnegative homogeneous surplus with quadratic mixed sum at any one of the contracting places. There is no regularity hypothesis on the surplus.

The [separated-orbits argument](shared-kernel.md#why-nonquadratic-readings-are-detected) cannot apply here. Two projective planes in projective three-space always meet. We use a cyclic average with an inverse that spreads small corrections over 29 positions. Even though different translates intersect, very few positions on any one cycle can be involved in those intersections.

## A cyclic interpolation lemma

Let $p=29$ and let $\chi$ be the quadratic character modulo $p$, with $\chi(0)=0$. A permutation $A$ of a set $\Omega$ satisfies $A^p=1$. A group $\Gamma$ acts on the same set, with a character $\varepsilon:\Gamma\to\{1,-1\}$. No commutation with $A$ is assumed. Given $C\subseteq\Omega$ put
$$
                 S=\bigcup_{j\bmod p} A^j C.
$$
Call a point $x$ exceptional if $g x\in S$ for some $1\ne g\in\Gamma$. Assume for every $x$ that among $A^i x$, with **indices** counted modulo $p$,

1. at most three indices give members of $C$,
2. at most three indices give exceptional points.

Define
$$
       (L f)(x)=\frac1p\sum_{j\bmod p}(1+\chi(j)) f(A^j x).
$$
Then $L$ is invertible on bounded functions, and there is a bounded $f\ge0$, zero on $C$, such that
$$
       Lf=1+h,\qquad h(gx)=\varepsilon(g)h(x),\qquad |h|<1/5.       \tag{1}
$$

Indeed its inverse is
$$
       (R h)(x)=\sum_{j\bmod p}(1/p+\chi(-j))h(A^j x).
$$
This follows from the autocorrelation of $\chi$, equal to $p-1$ at zero and $-1$ elsewhere. For a nonzero shift $a$, sum $\chi(t/(t+a))$ over $t\ne-a$ to obtain the latter value. On the full cycle the matrix $R$ satisfies
$$
        RR^t=pI-(1-1/p)\mathbf1\mathbf1^t,\qquad |R_{ij}|\le r=30/29 .
$$
Each orbit in $S$ has length $p$ by the first assumption. On one such cycle let $I$ index its contacts in $C$ and $J$ its nonexceptional positions. Choose
$$
       M=R_{I,J}R_{I,J}^t,\qquad
       h_J=-R_{I,J}^t M^{-1}\mathbf1,\qquad h_{J^c}=0 .
$$
In the maximum row-sum norm,
$$
           \|pI_{\lvert I\rvert}-M\|_\infty
               \le 3b,\qquad b=1-1/p+3r^2 .
$$
Thus $\|M^{-1}\|_\infty\le1/(p-3b)$ and $|h|\le3r/(p-3b)<1/5$. We get $(Rh)_I=-\mathbf1$. At every other row in this cycle the inner product restricted to $J$ with each contact row has magnitude at most $b$. Thus $|Rh|\le3b/(p-3b)<1$ there.

Make these choices on every cycle in $S$. The nonexceptional points of $S$ have trivial $\Gamma$-stabilizers and each of their $\Gamma$-orbits meets $S$ only once. Extend their values by the character, setting $h=0$ on all remaining orbits. This agrees with every prescribed zero at an exceptional point of $S$. Outside $S$, any nonzero value of $h$ is at an exceptional point. Consequently on cycles outside $S$, $|Rh|\le3r/5<1$, including on cycles of length one. Now $f=1+Rh$ proves (1).

## Four nonzero coordinates for every group element

Start with the fixed presentation with recursively enumerable complete word problem and the list in the [parity lemma](odd-relations.md#an-undecidable-parity-of-products) for a word $w$. Include inverses of all the fixed generators in the list, without adding the inverse of the last, variable generator. Denote this list in $F\times F$ by $\mathcal T$ and its length by $d$.

* If $w=1$ in the presentation, there is a positive word of odd length in $\mathcal T$ giving the identity. Indeed the last element belongs to the normal closure in the first factor as in the parity proof. Its inverse is an even length word in the fixed generators and their inverses.
* Otherwise there is a character of the generated subgroup taking all the listed elements to $-1$.

Use the [quaternion units and free generators](odd-relations.md#integral-transformations-with-four-disjoint-orbits) over $K_0=\mathbb Q(\sqrt5)$, with $\alpha=(3+\sqrt5)/2$, $\delta=\alpha^2-1$, $i^2=j^2=\delta$, $ij=-ji$. In this section write $a=\alpha+i$, $b=\alpha+j$ and $C_n=a^n b a^{-n}$. They give a free family $(C_n)_{n\in\mathbb Z}$ even projectively. Embed the **two** copies of $F$ using distinct blocks
$$
                         C_{2u}C_{2u+1},\qquad u\ge1 ,
$$
assigning a different $u$ to each symbol in either copy. Use the action $y\mapsto l y r^{-1}$ for a pair $(l,r)$, in the basis $1,i,j,ij$. Denote its matrices by $g$. They and their inverses preserve the lattice over $\mathbb Z[\alpha]$. At any embedding with $\alpha<1$ they preserve the Hermitian norm squared
$$
           Q(y)=|y_1|^2-\delta(|y_2|^2+|y_3|^2)+\delta^2|y_4|^2.
$$
Here and below constants in a form are taken at the indicated embedding.

**Every nonidentity pair has all four entries of the first row nonzero.** The scalar component of $l y r^{-1}$ is the scalar component of $(r^{-1}l)y$ by cyclicity of reduced trace. Thus it suffices to check all four coordinates of $z=r^{-1}l$. A nonidentity pair gives a nonempty reduced block word. There is no cancellation on expanding its blocks. The scalar component cannot vanish, since then $z^2$ is scalar. If a coefficient at $i,j$ or $ij$ vanishes, conjugation by that basis element sends $z$ to $z^{-1}$ by the norm-one identity. Conjugation by $j$ or $ij$ takes every $C_n$ to $C_{-n}$ or $C_{-n}^{-1}$ respectively, impossible with positive indices. Conjugation by $i$ sends each $C_n$ to $C_n^{-1}$. Equality would require the expanded word to read the same forwards and backwards, including exponent signs. Its first and last signed letters cannot be equal since the possible first and last signed letters of blocks and inverse blocks are disjoint.

In particular the representation is faithful projectively, including after extension of scalars. We can identify the subgroup generated by $\mathcal T$ with its projective action $\Gamma$.

## Few positions can meet translated contacts

Set $\zeta=\exp(2\pi i/29)$, $\theta=2\cos(2\pi/11)$, $K=K_0(\zeta,\theta)$. The degrees of $\zeta$ over $K_0$ and $\theta$ over $K_0(\zeta)$ are 28 and 5 by the coprime cyclotomic conductors $5,29,11$. Use
$$
       A=\operatorname{diag}(1,\zeta,\zeta^2,\zeta^3),\quad
       v=(0,1,-1,0)^t,\quad
       J=I+v(\theta,1,1,1).
$$
Both $A$ and $J$ have integral inverses. Write $M=K^5$, $W=\{\sum x_i=0\}$ and identify $K^4$ with $W$ by the map $F_0$ whose first four output coordinates are $Jy$ and whose last is minus their sum. All actions on $W$ below use these $y$ coordinates.

For a positive integer $b_0$ let
$$
                U=\alpha^{b_0}\operatorname{diag}(\alpha,\alpha^2,
                                              \alpha^3,\alpha^4,\alpha^5).
$$
The hyperplanes $U^kW$ have normals spanning the full dual by Vandermonde, with infinite orbit. Let $\Omega=\mathbf P^3(K)$ and let $C$ consist of the projective points of contacts $W\cap U^{-k}W$ for all nonzero $k\in\mathbb Z$. Their equations in $\Omega$ are
$$
              n_k Jy=0,\qquad n_k=(\alpha^{k l}-\alpha^{5k})_{l=1}^4 .
$$
All entries of $n_k$ and also $n_k v$ have the same strict sign at the displayed real place.

We use one small determinant fact. For distinct indices $i_a\bmod29$, $1\le a\le4$, a matrix with rows
$$
       (c_{a0},\,c_{a1}\zeta^{i_a},\,c_{a2}\zeta^{2i_a},
                                             \,c_{a3}\zeta^{3i_a})
          \quad(c_{ab}\in K_0^\times)
$$
is nonsingular. Among the 24 residues $\sum_a i_a t_a$ for permutations of $0,1,2,3$ at least one occurs just once. To check this, translate, dilate and permute the indices to $(0,1,u,v')$, $2\le u<v'\le28$. The [351-row check](check_common_hyperplane.py) gives at least two singletons in each row. A singleton gives a nonzero coefficient in the determinant expansion and some residue has zero coefficient. These cannot be the coefficients of a relation among the 29 powers, by the degree of $\zeta$.

We verify both hypotheses of (1).

* Four contact positions on one cycle would give four equations with rows $n_{k_a}J A^{i_a}$ annihilating one nonzero vector. In their determinant, only the first column uses $\theta$. Its coefficient of $\theta$ uses $n_{k_a}v$ in that column and $n_{k_a,l}+n_{k_a}v$ times the indicated phases in the others. The determinant fact gives a nonzero coefficient.
* Four exceptional positions would give four rows
  $$
              n_{k_a}J A^{-j_a}g_a A^{i_a},\qquad g_a\ne 1 ,
  $$
  annihilating one nonzero vector. Now the coefficient of $\theta^4$ in the determinant takes the first row of each $g_a$, multiplied by $n_{k_a}v$ and then on the right by $A^{i_a}$. The intermediate $A^{-j_a}$ contributes no factor in its first coordinate. Again the coefficient is nonzero by the first-row property and the determinant fact.

In both cases the determinant has degree at most four over $K_0(\zeta)$, so cannot vanish at $\theta$. This verification is simultaneous for all words in the group and every positive or negative contact time.

## Fixed integral data and all places

Use $\Lambda=\mathcal O_K^5$, the full ring of integers in each coordinate, and put
$$
 b=(1,1,1,1,-3)^t,\qquad P=I-b\mathbf1^t,\qquad D=\alpha^m P.
$$
This is a projection $P$ onto $W$ with kernel $Kb$. For each $j\bmod29$ include, with multiplicity $1+\chi(j)$, the following block of mixed maps:
$$
        d\ \text{copies of } A^j D,\qquad
                   A^j T D\quad (T\in\mathcal T).                 \tag{2}
$$
As stipulated, $A$ and $T$ act via $F_0$. Thus $A^j T$ applies $T$ first. The only varying matrices come from one member of $\mathcal T$ and the 15 indices with positive multiplicity. The maps all take $\Lambda$ onto $W\cap\Lambda$ and act there by automorphisms, since $\alpha$ is a unit and every change of coordinates used on $W$ is unimodular. The return also acts bijectively on $\Lambda$.

The unital rational algebra is $M_5(K)$. Indeed the five powers of $\alpha$ on the diagonal of $U$ have distinct irreducible quadratic polynomials. Hence we have the diagonal units with $K_0$ coefficients. All off-diagonal entries of $D$ are nonzero, so we get $M_5(K_0)$. Since the block at $j=1$ includes $AD$, we can take its entries in the original coordinates of $W$ by using the $K_0$-basis $e_i-e_5$. Removing $\alpha^m$ gives $J A J^{-1}$. Its $(4,4)$ and $(2,1)$ entries are
$$
                  \zeta^3,\qquad (1-\zeta)^2\theta .
$$
Sandwiching by matrix units supplies the scalar field they generate over $K_0$, which is $K$.

At every finite place $D$ has a unit eigenvalue, so the finite test fails. Where $\alpha>1$ all eigenvalues of $U$ are expanding, and the spectral radius on forms is strictly greater than one by the pure term alone. Where $\alpha<1$ take $b_0,m$ fixed large enough that
$$
        \|U\|^2+2\sum_{B\text{ in (2)}}\|B\|^2<1 .
$$
This can be done effectively for all inputs at once. In the $y$ coordinates the relative maps are isometries for $Q$, including the phases in $A$. Passing to the five coordinates and using $P$ costs a fixed norm bound at each of finitely many embeddings. The display gives spectral radius strictly less than one by taking the operator norm on forms. These estimates are uniform in $w$.

## The two directions

It remains by the [functional criterion](nonquadratic-images.md#an-exact-criterion-with-one-nonperiodic-hyperplane) to test a contracting place. Write the surplus on $W$ as
$$
                a(F_0 y)= Q(y) f([y]),\qquad a(0)=0 .
$$
A nonnegative surplus giving a quadratic mixed sum has bounded $f$, since the sum includes $a\circ D$ and $D$ has a linear section. Conversely any such bounded nonnegative $f$ is admissible if $a$ is nonzero, agrees at contacts and gives a quadratic sum. Let
$$
             (Bf)(x)=d^{-1}\sum_{T\in\mathcal T} f(Tx).
$$
Then the mixed sum divided by $dp$, before the common pullback by $D$, is
$$
                        Q(y)\,[(I+B)L f]([y]).                    \tag{3}
$$
This order of operations follows from (2) and uses no commutation of $A$ and $T$.

When $w\ne1$, use the sign character in (1). The resulting $f$ vanishes at both ends of every contact and $(I+B)L f=2$ since $Bh=-h$. This gives the required surplus.

When $w=1$, a positive identity word of odd length $l$ gives $B^l=\eta I+(1-\eta)B'$ with $\eta=d^{-l}>0$ and $B'$ an average of isometric substitutions. Thus $I+B^l$ has a bounded inverse by a geometric series. Multiplying by the alternating polynomial $I-B+\cdots+B^{l-1}$ inverts $I+B$. The finite-dimensional space of ratios of Hermitian forms to $Q$ is closed and preserved by these substitutions and by the cyclic inverse $R$. Hence if (3) is quadratic, $f$ is itself such a ratio. The surplus would be a nonnegative quadratic form agreeing on all contacts, with equality extending from $K$-vectors by density on each individual subspace. The [quadratic contact lemma](hyperplane-spectrum.md#a-quadratic-surplus-can-live-only-on-a-pencil) forces it to vanish since the normals span more than two dimensions. There is no law.

This proves hardness, including at a single contracting place for the surplus problem. The [finite balance certificate](2026-12-26-ranks.md#the-certificate-and-the-representation) gives the co-recursively-enumerable upper bound for list existence, and [singularity](partial-fitting.md#finiteness-and-the-obstruction) gives multiplicity whenever laws exist.
