# A separable plane in every two-ququint PPT state

Research manuscript, December 13, 2026.

**Theorem.** On $\mathbb C^5\otimes\mathbb C^5$, every PPT state admits a rank-two orthogonal projection on the first subsystem whose compression is a separable positive operator. In particular its Schmidt number is at most four.

The idea is to perform the elimination of [Lee, *Every two-ququart PPT state has Schmidt number at most three*](https://arxiv.org/abs/2612.11228) twice. The basis of the plane may change between the two eliminations. To find both choices simultaneously we use a mod-two obstruction on a Grassmannian times a flag manifold. It is important to choose **unoriented** axes on the plane. The obstruction records the possibility that the two basis lines exchange.

## 1. Elimination on a fixed plane

Let $S$ be a two-dimensional complex Hilbert space, $B$ a complex Hilbert space of dimension $m$, and $H>0$ on $S\otimes B$. Given a line $L\subset B$ put $B'=L^\perp$. The diagonal block $Q$ on $S\otimes L$ is canonically a positive operator on $S$. Use the real three-dimensional space
$$
                A=\{C=C^*\in\operatorname{End}(S):
                                        \operatorname{Tr}(C Q)=0\}.
$$
There is a real linear map
$$
    \Psi:A\longrightarrow \operatorname{Hom}_{\mathbb C}(L,B'),\qquad
           C\longmapsto P_{B'}\operatorname{Tr}_S[(C\otimes I)H]|_L. \tag{1}
$$
The target is viewed as a real space. Let $K$ be the Schur complement in $H$ of the block on $S\otimes L$, acting on $S\otimes B'$. It is strictly positive and varies continuously with all the data.

**Lemma.** If $H$ is PPT and $\operatorname{rank}_{\mathbb R}\Psi\le1$, then $K$ is PPT. If also $K$ is separable then $H$ is separable.

**Proof.** Filter on $S$ by $Q^{-1/2}$, so $Q$ becomes the identity. This just changes coordinates in (1) by an invertible congruence on $C$, and filters $K$ by the same local change as $H$. Both PPT and separability are preserved in both directions. Now $A$ consists of the traceless Hermitian matrices. The kernel in (1) contains a real plane. Take an orthogonal axis to it in the Hilbert–Schmidt metric and diagonalize a nonzero matrix on this axis by a unitary on $S$. Thus the two off-diagonal Hermitian matrices in the resulting basis belong to the kernel.

Write the filtered operator as
$$
                         \begin{pmatrix}D_0&F\\ F^*&D_1\end{pmatrix}.
$$
By the two kernel conditions, $P_{B'}F|_L=P_{B'}F^*|_L=0$. The components on $L$ vanish too since $Q=I$. Hence both $F$ and $F^*$ kill $L$.

For a unit $w\in L$ the columns at $e_j\otimes w$, $j=0,1$, are $e_j\otimes D_jw$ for both the filtered operator and its partial transpose on $S$. The diagonal block on these two coordinates is the identity. Subtract the sum of the two projectors onto these unnormalized columns. It is a separable operator invariant under this partial transpose. In either matrix the remainder is positive by the Schur complement, is zero on $S\otimes L$, and restricts respectively to the filtered $K$ and its partial transpose. This proves both assertions. $\square$

## 2. Finding two successive eliminations

For now assume the given PPT state $\rho$ is strictly positive. Use the base
$$
       X=\operatorname{Gr}_{\mathbb C}(2,5)\times
                        \operatorname{Flag}_{\mathbb C}(1,2;5).
$$
The first factor gives the plane $S$ on the first subsystem. The second gives two successive orthogonal lines $L_1,L_2$ on the other subsystem, namely the flag line and its orthogonal complement inside the flag plane. Start with the compression of $\rho$ to $S\otimes\mathbb C^5$ and take (1) for $L_1$. For the second map use its Schur complement on $S\otimes L_1^\perp$ and the line $L_2$. Both maps exist over the entire base. Strict positivity for the second map holds regardless of the rank of the first.

The two source bundles are each isomorphic, as real bundles, to the traceless Hermitian bundle of $S$, by congruence using the corresponding positive $Q$. Write $F_i$ for the two complex target bundles, of ranks $4,3$ respectively. Use mod-two cohomology and write
$$
                 x=c_1(S),\qquad y=c_1(L_1),\qquad z=c_1(L_2)
$$
for the reduced Chern classes. The total Stiefel–Whitney class of either source is $1+x$. Indeed after splitting $S$ into lines its traceless Hermitian bundle splits into a trivial real line and the realification of the complex line of homomorphisms between the two lines. Its second class is the difference of their first Chern classes, equal to $x$ modulo two.

We explain the calculation detecting a rank at most one in (1). For a real rank-three source bundle $A$ with $w(A)=1+x$ and a complex rank-$n$ target $F$ introduce the real projective bundle $\pi:\mathbb P_{\mathbb R}(A)\to X$ of axes. Let $\ell$ be the tautological real line and $U=\ell^\perp$ inside $\pi^*A$. A map as in (1) gives a section of $\operatorname{Hom}_{\mathbb R}(U,F_{\mathbb R})$ by restriction, where the pullback of $F$ is implicit. A zero is precisely a choice of kernel plane. For
$$
                       C_j=\sum_{k=0}^j x^{j-k} c_k(F)
$$
we have the fiber-integration identity
$$
     \pi_* w_{4n}(\operatorname{Hom}_{\mathbb R}(U,F_{\mathbb R}))
                            =C_n C_{n-1}.                            \tag{2}
$$

Here are details using the usual splitting principle, Whitney product formula and real projective bundle formula. Put $t=w_1(\ell)$, so that $t^3+x t=0$ and $\pi_*t^2=1$. With real line roots $u_1,u_2$ of $U$ we have $u_1+u_2=t$, $u_1u_2=x+t^2$. Set $P(b)=\sum_{k=0}^n b^{n-k}c_k(F)$. The top class on the left before integration equals
$$
                                P(u_1^2)P(u_2^2),
$$
since tensoring a complex line viewed as a real plane with a real line of first class $u$ adds $u^2$ to its second class. The product is a polynomial $R(t^2)$ in $t^2$, since it is symmetric in the squares of the two roots. Now $\pi_* R(t^2)=(R(x)+R(0))/x$, with this quotient taken in formal polynomials before substitution in the base. Indeed $\pi_*t^{2j}=x^{j-1}$ for $j\ge1$. At $t^2=x$ the squares have sum $x$ and product zero, giving $R(x)=P(0)P(x)$. At $t^2=0$ the squares both specialize to $x$, giving $R(0)=P(x)^2$. This proves (2).

Apply this construction to both maps, taking the fiber product over $X$ of the two projective bundles. If the two sections have no simultaneous zero, the top Stiefel–Whitney class of their direct sum vanishes. Integrating along both fibers would give
$$
                   D_1D_2=0,\qquad
                    D_1=C_4^{(1)}C_3^{(1)},\quad
                    D_2=C_3^{(2)}C_2^{(2)},                         \tag{3}
$$
by (2) and the product formula, where the superscripts denote the respective targets. No transversality is required for this implication.


## 3. The obstruction is nonzero

The two target bundles have total Chern classes
$$
        c(F_1)=(1+y)^5,\qquad c(F_2)=\frac{(1+z)^5}{1+y+z}.
$$
Indeed $F_1=\operatorname{Hom}(L_1,\mathbb C^5/L_1)$, and $F_2=\operatorname{Hom}(L_2,\mathbb C^5/(L_1\oplus L_2))$. Add back the trivial line of endomorphisms of the respective source line, and for the second formula also account for $\operatorname{Hom}(L_2,L_1)$. In particular
$$
 \begin{aligned}
 D_1&=(x^4+x^3y+y^4)(x^3+x^2 y)=x^5 y^2+x^3 y^4,\\
 D_2&=\big(x^3+x^2 y+x y(y+z)+y(y+z)^2\big)
                   \big(x^2+x y+y(y+z)\big).
 \end{aligned}
$$
For the first equality we used $x^7=0$ by dimension on the Grassmannian and $y^5=0$ on the first projective space of the flag. In $D_2$ the degree in $z$ is at most three and its $z^3$ coefficient is $y^2$.

Integrate $x D_1 D_2$ on $X$. Choosing $L_2$ over $L_1$ has fiber $\mathbb C\mathbb P^3$, so only the $z^3$ term contributes and its fiber integral is one times the coefficient. Hence
$$
              \int_X xD_1D_2
                   =\int_{\operatorname{Gr}(2,5)} x^6
                             \int_{\mathbb C\mathbb P^4} y^4
                   =1\pmod 2.                                      \tag{4}
$$
For the Grassmannian integral one may use its Plücker degree five, or calculate directly. Lift to the flag of a line inside its plane and integrate $y(y+z)^6$ there, using $y,z$ for the analogous line classes on this copy of the flag. The extra $y$ integrates to one on the fiber over the Grassmannian. Viewed instead over $\mathbb C\mathbb P^4$ with first line $L_1$, the projective bundle of $\mathbb C^5/L_1$ sends $z^3,z^4$ to $1,y$ and higher powers to zero, by the projective bundle formula and $c(\mathbb C^5/L_1)^{-1}=1+y$. Thus the integral is $\binom63+\binom64=1$ modulo two.

The contradiction to (3) gives a simultaneous zero. The lemma in §1 now applies twice in order. After the two Schur eliminations the remaining operator is PPT on $2\times3$, hence separable by the Peres–Horodecki criterion. Applying the separability conclusion of the lemma twice in reverse order proves separability of the plane compression.

For a general PPT state apply the result to $\rho+\epsilon I$ as $\epsilon\downarrow0$, taking a convergent subsequence of planes by compactness. The limiting compression is separable by closedness of the separable cone, which follows from compactness of the normalized product projectors and their convex hull. The compression may be zero.

Finally a rank-two plane compression in the separable cone implies Schmidt number at most four for the original state, including the zero-compression case. Factor $\rho=XX^*$ and the projected state as $YY^*$ with product columns of $Y$. Pad both factors by zero columns to common width. The projected $X$ and $Y$ have identical row Gram matrices, so a unitary on the right takes the former to the latter. Use that unitary on $X$. Each new column has Schmidt rank at most one on the plane and at most three on its complement, hence at most four in total. This proves the theorem. $\square$

