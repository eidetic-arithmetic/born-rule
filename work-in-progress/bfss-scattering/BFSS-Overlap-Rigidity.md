# Eight surviving charges on the overlap of a pair and three free particles

In a region with a large pair separation and a still larger spectator distance, one can expand first in the spectator distance, then in the pair variable. A possible discrepancy between the two free descriptions would be a singular multipole depending on the spectator momentum. We prove a rigidity statement for precisely these terms. It uses eight complex charge labels on a null cone even though the original physical equations use real spinors.

## 1. A half-dimensional set of labels

Write $c,y\in\mathbb R^9$ for spectator and pair Jacobi variables. Put $D_v=\theta_c(\gamma(p_c)v)$, $d_v=\theta_y(\gamma(p_y)v)$ with $p=-i\partial$, graded tensor product in that order. The $\gamma_i$ are real symmetric nine-dimensional Clifford matrices on the sixteen labels. Thus $D_v$ acts on the single spectator spin $\mathcal S$ and on $\mathcal S\widehat\otimes\mathcal S$ by the first factor. Use complex bilinear continuation. For any nonzero null vector $z\in\mathbb C^9$ set
$$
                L_z=\ker\gamma(z)=\operatorname{im}\gamma(z) .
$$
This is an eight-dimensional maximal isotropic subspace by the Clifford relations.

### Lemma 1. An intertwiner for eight labels

Suppose $M$ is a differential operator in $c$ from spectator spin to spectator spin with arbitrary finite auxiliary output multiplicity, of order at most three. Its coefficients at order $j$ are smooth off zero of degree $j-n$, where $3\ge j\ge0$ for the occurring orders and $j<n\le7$. If
$$
               D_v M=M D_v\qquad(v\in L_z)
 \tag{1}
$$
on the punctured space, then $M=0$. The auxiliary output can in particular be the second spin factor.

**Proof.** Extend coefficients by local integration. Every coefficient of the defect in (1) at derivative order $j$ has degree $j-n-1>-9$, so there is no point-supported defect. Fourier transform in $c$ and use mean momentum $a$ and transfer $\xi$. For real $\xi\ne0$ the kernel is smooth in $\xi$ and polynomial of degree at most three in $a$. Smoothness follows by a dyadic partition and integration by parts at infinity. Each auxiliary component obeys
$$
   \theta_c(\gamma(a+\xi/2)v)M(a,\xi)
              =M(a,\xi)\theta_c(\gamma(a-\xi/2)v).
$$
No energy restriction occurs here. The skew form on $L_z$ given by
$$
                K(v,w)=v^t\gamma(a)\gamma(\xi) w
$$
is nondegenerate for generic complex $a$ whenever $z\cdot\xi\ne0$. Indeed take $a\perp z$ with $a^2\ne0$. Then $\gamma(a)$ preserves $L_z$ and is invertible there. The map $\gamma(\xi):L_z\to\mathbb C^{16}/L_z$ is an isomorphism because $\gamma(z)\gamma(\xi)w=2(z\cdot\xi)w$ for $w\in L_z$. The pairing of $L_z$ with this quotient is perfect. Skewness holds for all $a$ since the symmetric part is a multiple of the label metric restricted to $L_z$.

The [exterior multiplication and contraction calculation](BFSS-Many-Center-Division.md#lemma-2-degree-along-a-ray-in-the-shell) uses just the skewness of this restricted form. In detail on a ray $a\mapsto t a$ the eight equations are $\epsilon_i+t\sum_jK_{ij}\iota_j$ on an exterior algebra with multiplicity, with $\epsilon_i$ creation and $\iota_j$ contraction. This follows from the left and signed right Clifford actions as in (4)–(5) of that proof, changing the grading on odd components to obtain the ordinary intertwining equation. The common kernel is the top exterior power acted on by the exponential of $-t\sum K_{ij}\iota_i\iota_j/2$. Its scalar exterior component contains the top coefficient times a nonzero constant times $t^4$. Thus a nonzero polynomial intertwiner would have degree at least four. Polynomial continuation in $a$ permits the complex choices above. The kernel is zero off $\xi=0$ by density and smoothness. Its coefficients in position could then only be polynomials, excluded by $j<n$. $\square$

## 2. The two-scale equations

Use homogeneous differential operators in $c$ with values in smooth spin functions of $y\ne0$. They send one spin to the product of two spins and have no right derivatives in $y$. A term $U_n$ of spectator weight $n$ has homogeneous coefficients $|c|^{j-n}$ times smooth direction functions at right derivative order $j$. Permit finite powers of $\log |y|$ multiplying each indicated homogeneous degree in $y$.

### Theorem 2. Rigidity through four additional inverse powers

Fix a real number $0\le b<5$. Suppose for $n=0,\ldots,9$ the $y$ degree of $U_n$ is $-9+n-b$ and
$$
       d_v U_0=0,\qquad
       d_v U_n=-\big(D_v U_{n-1}-U_{n-1}D_v\big)
                                \quad (1\le n\le9)
 \tag{2}
$$
for every $v$, on the product of punctured spaces. At $1\le n\le4$ require right order at most $\min(3,n-1)$. For $b=0$ exclude a nonzero $y$-constant at $n=9$ when all earlier corrections vanish. If $U_0=0$ then every $U_n=0$. The same holds for the corrections when $b=0$ and
$$
                  U_0 f=f(c)\widehat\otimes
                        |y|^{-9}Y(\widehat y)
$$
up to a scalar, with $Y$ the [binary singlet](BFSS-Constituent-Exchange.md#3-moving-the-free-equation-to-a-pair-diagonal).

The label $b$ measures an extra loss of homogeneity under simultaneous rescaling of $c,y$ and their momenta, relative to the degree $-9$ tail. The statement is about the coefficient equations. It requires no smallness of the ratio between two fixed spin polarizations and no exchange projection on the spectator.

**Proof.** The allowed $U_0$ commutes with the spectator charge in the sense of (2) and solves every internal charge equation by the [free binary equation](BFSS-Three-Color-Source.md#3-three-free-constituents-and-the-source-on-a-labeled-pair). Subtract it. Take a first remaining nonzero $U_n$, $n\ge1$. Then $d_v U_n=0$ for every $v$, so each coefficient is harmonic in $y$. On spherical harmonics of degree $l$ the radial roots are $l,-7-l$ and are simple. Consequently no logarithm survives and only those degrees are possible. No nonnegative degree is available except the excluded constant. Write
$$
               U_n=|y|^{-7-2l}\,P_l(y),\qquad
               l=2+b-n\in\mathbb Z_{\ge0},
$$
with harmonic polynomial coefficients in $y$.

In fact $l$ must be at least two. On the null cone $z^2=0$ the leading derivative in the equation of $P_l$ gives
$$
          \theta_y(\gamma(z)v)P_l(z)=0\qquad\text{for every }v.
 \tag{3}
$$
The derivative of $P_l$ itself comes with a factor $y^2$ after clearing the radial power. On the second spin module the common kernel in (3) is a line since the creation labels span $L_z$. It is spanned by $z\otimes z$ in the $44$ by [the null polarization calculation](BFSS-Cubic-Sewing.md#3-massless-spaces-and-the-number-of-invariants). Each spectator matrix entry of $P_l$ on the punctured quadric thus equals that polynomial times a regular scalar function of degree $l-2$, by division on charts where an entry is nonzero. The quadric is normal and the origin has codimension eight. The scalar extends polynomially, hence vanishes at negative degree. A harmonic polynomial vanishing on the cone must vanish identically, since it would be a multiple of $y^2$, orthogonal to the harmonic space for the factorial monomial inner product. This proves $l\ge2$.

It follows that $n\le b<5$ and the next equation in (2) is available. The coefficient $U_{n+1}$ is harmonic as well. Apply $d_v$ for any real unit label to that equation and use $d_vD_v=-D_vd_v$ and $d_vU_n=0$. Thus $U_{n+1}$ is a radial power times a harmonic polynomial of degree $l-1$, without a logarithm. Clear the common radial factor $|y|^{-7-2l}$ in the equation for it. The term from differentiating its polynomial contains $y^2$, and the radial term contains $\theta_y(\gamma(y)v)$. Evaluate at $y=z$ null, and now take $v\in L_z$. Both terms vanish. We obtain
$$
                      D_v P_l(z)=P_l(z)D_v\qquad(v\in L_z).
$$
By Lemma 1 this forces $P_l(z)=0$ on the whole null cone. Harmonicity gives the contradiction as before. $\square$

The successor equation is important. A simultaneous free pair multipole alone would satisfy (3) with no such restriction on its coefficients in $c$. It is the ability to continue by **one** more spectator weight that makes the eight additional equations available.

[Checks](checks/check_bfss_overlap_rigidity.py) test the restricted Clifford ranks at complex null vectors, the radial powers and the ranges of the first possible multipoles.
