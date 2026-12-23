# A polynomial numerator for the two-color BFSS interaction

The [first threshold coefficient](BFSS-Threshold-Amplitude.md#theorem-1-the-threshold-collision-operator) determines the singular part of the interaction even for **two successive transfers**. We prove this before estimating the second scattering term. The point is that the free equation leaves a choice in extending a vertex away from equal energies. One can make this choice with just a single quadratic denominator and recover the residue of the product without computing the individual spin tensors.

## 1. The vertex and its residue

Use the physical undeformed relative $SU(2)$ model of [OpenAI, Sections 1–2](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), and the [exterior series](BFSS-Exterior-Charges.md#3-a-single-slow-space-for-all-the-charges) in trace-orthonormal coordinates. Write $h=-\Delta_c/2$ on the nine-dimensional slow space, and use the unitary Fourier transform with phase $-ip\cdot c$. A kernel in momentum variables acts against $dp$. Set
$$
 q=p'-p,\quad a=(p'+p)/2,\qquad
 C_*=\frac{1}{256\pi^5(\sqrt2)^3}.
$$
Use $q^2=q\cdot q$, bilinear also on complex vectors. Write $U(u,v)=L(u)L(v)^*$ on real unit vectors for the [spin transport](BFSS-Supersymmetric-Scattering.md#5-untwisting-the-clifford-action-and-exchange), $\Pi$ for slow parity, $\operatorname{tr}=256^{-1}\operatorname{Tr}$.

### Theorem 1. Removal of extra transfer denominators

In the formal isometric slow lift we may choose the weight-eleven effective operator $V$ on $c\ne0$ to have a distributional extension with momentum kernel
$$
                 W(p',p)=\frac{P(p',p)}{(p'-p)^2}
\tag{1}
$$
for a spin matrix polynomial homogeneous of total degree four. This choice preserves formal self-adjointness, rotations, grading, exchange and the order bounds of the exterior series. For $u^2=v^2=u\cdot v=1$, with at least one of $u,v$ real,
$$
                      P(u,v)=-C_* U(u,v)
\tag{2}
$$
where $U$ is extended polynomially on the complex unit quadrics. In particular for real unit $n',n$ with $-1<t=n'\cdot n<1$, on the simultaneous equations
$$
       \ell^2=1,\qquad (\ell-n)^2=(\ell-n')^2=0
$$
we have
$$
 \boxed{\quad
 P(n',\ell)P(\ell,n)=C_*^2 U(n',n),\qquad
 \operatorname{tr}\big(P(n',\ell)P(\ell,n)\Pi^b\big)
   = C_*^2\left(\frac{1+(-1)^b t}{2}\right)^4,\quad b=0,1 .
 \quad}
\tag{3}
$$
These are identities of polynomial restrictions. They will be used to divide the two-vertex numerator in a real momentum integral. No complex resolvent continuation is assumed.

## 2. Information at the real forward pole

Start with the original weight-eleven operator $V_0$ and its Weyl kernel $W_0(q,a)$ constructed by [the finite-part extension (6)](BFSS-Threshold-Amplitude.md#3-the-singular-part-of-the-exterior-coefficient). We write this kernel in difference and average coordinates to distinguish it from (1). It is a polynomial of degree at most four in $a$. At degree $j$ its coefficient in $q$ is homogeneous of degree $2-j$, with a possible added $\log |q|$ times a polynomial of degree $2-j$. All statements initially concern $q\ne0$. The coefficients on the unit sphere are finite sums of spherical harmonics. Indeed covariance puts the span of their scalar components under rotations in a finite-dimensional space, since both spin and the order-$j$ tensor index are finite-dimensional. Each such space on a sphere is a sum of finitely many harmonic types, by the ordinary spherical harmonic decomposition. The same reasoning applied to $L(n)$ by conjugation covariance shows that it and the function $n\mapsto L(n)^*$ have polynomial extensions to the unit quadric. We extend the latter function as a polynomial, with no conjugation of the complex argument. The inverse and product identities of $U$ extend there since the real sphere is Zariski dense in the quadric, also seen from stereographic coordinates.

On the unit sphere put $q=n'-n$, $a=(n'+n)/2$. We claim
$$
     W_0(q,a)+W_0(2a,q/2)\Pi
             =-\frac{C_* U(n',n)}{1-t^2}+F(n',n)
\tag{4}
$$
with $F$ a matrix polynomial on the two spheres. In fact the left side divided by two is the exchange projection of the kernel, with the reflection on the input. By [the stationary high-orbital coefficient](BFSS-On-Shell.md#theorem-1-high-orbital-compression-at-threshold) and [the complete leading amplitude](BFSS-Threshold-Amplitude.md#theorem-1-the-threshold-collision-operator), the claimed equality holds when compressed on both sides to ordinary orbital degrees at least three, with $F$ then zero. The constants follow by dividing $i\pi C_*$ by $-2\pi i$ and removing the exchange factor $1/2$. Every kernel in this comparison is bounded as an angular operator, and we extend the physical operators by zero on the exchange complement. The difference has at least one leg of degree below three in each remaining block. It is rotation equivariant. The rotation span of the low leg is finite, and its rotation types can occur at only finitely many orbital degrees on the other leg. Indeed a fixed type in a tensor product of the orbital representation with the spin space requires the orbital type to occur in the product of the fixed type with the dual spin space. Apply the same argument to the adjoint for the opposite leg. This proves the polynomial assertion, including all spin entries.

At fixed real $a\ne0$ take $q\perp a$ and $k=(a^2+q^2/4)^{1/2}$. Use $n'=(a+q/2)/k$, $n=(a-q/2)/k$. Since
$$
                      1-t^2=q^2 a^2/k^4,
$$
equation (4) shows that $q^2 W_0(q,a)$ is real analytic on this hyperplane at $q=0$. Indeed restore the homogeneous factor $k^2$, plus $\log k$ times the polynomial scaling residue. The reflected transfer is nonzero near this point and its coefficient is real analytic by the finite harmonic expansion. The product of $q^2$ with the first term on the right of (4) is regular as well. In particular all powers in the radial expansion of $q^2 W_0$ on this hyperplane are Taylor powers. Separating along rays gives no logarithms there, and at degree $j$ in $a$ we obtain a polynomial on $q\perp a$ homogeneous of degree $4-j$ in $q$. The separation works because the five radial degrees $4-j$ are distinct.

## 3. Extending from perpendicular pairs

We give the polynomial argument, since extending a smooth function from the energy shell without an order bound would lose the conclusion. For each $j$ let $G_j(q,a)$ be the corresponding part of $q^2 W_0$ restricted to $q\cdot a=0$. It is polynomial of degree $j$ in $a$ for fixed $q$ and, by Section 2, polynomial of degree $4-j$ in $q$ for fixed $a$. At fixed real $q\ne0$, evaluate it on the perpendicular projection of $a$. This gives a covariant polynomial in the ambient $a$ with finite harmonic coefficients in $\widehat q$. Its parity under $q\mapsto-q$ is $(-1)^{4-j}$ by the polynomial assertion on the perpendicular pairs. Thus, after multiplication by $(q^2)^m$ for a sufficiently large integer $m$, it is a polynomial $B(q,a)$ in both variables. Here one uses that the remaining radial degree at each harmonic is an even integer.

We can remove all $m$ factors in the quotient ring by $a\cdot q$. Suppose $m>0$. On $a\cdot q=0$ for every fixed nonzero real $a$ the polynomial $B$ is divisible by $q^2$ on that hyperplane. The same divisibility holds over the field of rational functions in $a$. For instance eliminate $q_1$ using $a_1\ne0$ and divide by the resulting quadratic as a polynomial in $q_2$ with the other components as parameters. Its leading coefficient is nonzero for generic $a$, and the remainder vanishes for every such real $a$, hence identically. Clearing denominators gives
$$
             b(a) B\in(q^2,a\cdot q),\qquad b\ne0 .
$$
The ideal on the right is prime over $\mathbb C$. To check this, first quotient by $q^2$, an irreducible quadratic. There $q_1$ is prime because the remaining quadratic at $q_1=0$ is still irreducible. The element $a\cdot q$ is nonzero modulo $q_1$. It follows by cancellation that the ideal it generates is saturated under multiplication by $q_1$. Localizing at $q_1$ and eliminating $a_1$ gives a domain, proving primality. No nonzero $b(a)$ belongs to the ideal, by setting $q=0$. Thus $B=q^2 B_1$ modulo $a\cdot q$, and we retain the required bidegree by homogeneity. Repeat. We have proved that $G_j$ agrees on perpendicular pairs with a genuine bipolynomial of degrees $(4-j,j)$.

Summing gives a polynomial $P$ in $p',p$ as in (1). Average over rotations, grading and exchange and take the self-adjoint part of the kernel. These operations preserve agreement on the shell by the same symmetries of $W_0$, using a self-adjoint finite part. For equal real energies away from zero transfer, $W_0=P/q^2$.

## 4. Implementing the choice of lift

At $q\ne0$, $W_0-P/q^2$ vanishes at $a\cdot q=0$, hence is divisible as a polynomial in $a$ by $a\cdot q$. Its quotient $X(q,a)$ has degree at most three in $a$ and is jointly homogeneous of degree zero apart from a possible logarithm. The logarithmic coefficient before division was a homogeneous polynomial of total degree two vanishing on the incidence hypersurface. It is a constant matrix times $a\cdot q$ by polynomial division and irreducibility. Consequently the only possible logarithm in $X$ is a constant matrix times $\log|q|$. The degree-$j$ coefficient of the homogeneous part is of degree $-j$ in $q$. All these coefficients are locally integrable through $q=0$, as are the original ones. Hence
$$
                  W_0-P/q^2=(a\cdot q)X
\tag{5}
$$
also as distributions. The finite parts used on the position side introduce no terms supported at $q=0$, since the transfer degrees are greater than $-9$.

In position variables $X$ is a skew-adjoint formal differential operator of weight nine and order at most three on $c\ne0$. Smoothness away from zero follows by Fourier transformation of the homogeneous harmonic components. The logarithm changes by a constant under dilation, whose inverse transform is supported at the origin, so also gives the stated weight off zero. Skew symmetry follows by swapping $p',p$ and taking adjoints in (5). We may impose all the same symmetries by averaging. Equation (5) is exactly $V_0-V=[h,X]$ on the punctured space. In particular $V$ is a differential operator of order at most four there, with coefficients obtained from derivatives of the nine-dimensional fundamental solution of the Laplacian.

In the [formal series of the exterior construction](BFSS-Exterior-Charges.md#5-from-the-cancellation-to-an-operator-estimate), change the lift $T$ to $T e^{-X}$ and conjugate the slow operators by $e^X$. These are finite operations at any specified index. The term $[X,h]$ at weight eleven changes $V_0$ to $V$. The index of $X$ in the lift is six and its order at most three, so the bounds $\operatorname{ord} T_j\le\lfloor j/2\rfloor$ and $\operatorname{ord} K_j\le\lfloor j/2\rfloor$ for $j\ne2$ are preserved. For the first commutator with $h$ use its scalar principal symbol. The change is even in the normal variable and formally unitary. The physical lifts are cut and truncated only after these operations, so nothing prescribes an interaction at the missing origin.

## 5. The two successive transfers

In (4) replace each term on the left by its polynomial numerator divided by its transfer square, as just proved. Multiply by $2(1-t)$ near $n'=n$:
$$
 P(n',n)+\frac{1-t}{1+t}P(n',-n)\Pi
          =-\frac{2C_*}{1+t}U(n',n)+2(1-t)F(n',n).
\tag{6}
$$
After multiplication by $1+t$ this is a polynomial identity on the two real spheres, hence on the complex unit quadrics. Putting $t=1$ proves (2). In particular it applies to each of the two transfers in (3). Such complex $\ell$ exist for every indicated $t$, for example
$$
 \ell=\frac{n+n'}{1+t}+i\sqrt{\frac{1-t}{1+t}}\,e,\qquad
                 e\perp n,n',\quad e^2=1 .
$$
The product of the two transport factors is $U(n',n)$ by polynomial continuation of the inverse identity. Taking the [two spin traces](BFSS-Threshold-Amplitude.md#2-a-trace-relation-on-the-full-sphere) proves (3), since $U(n',n)\Pi=U(n',-n)$. $\square$

### Corollary 2. The polynomial remainder

For real unit $n',n$ put
$$
        A=(\ell-n')^2,\qquad B=(\ell-n)^2,\qquad D=\ell^2-1 .
$$
Then for $b=0,1$ there are scalar polynomials $Q_{A,b},Q_{B,b},Q_{D,b}$ in $(t,A,B,D)$ of total degree at most three with
$$
 \operatorname{tr}\big(P(n',\ell)P(\ell,n)\Pi^b\big)
       = C_*^2\left(\frac{1+(-1)^b t}{2}\right)^4
              + A Q_{A,b}+ B Q_{B,b}+ D Q_{D,b}.
\tag{7}
$$
Indeed the trace is an invariant polynomial of total degree eight in three vectors. By the orthogonal invariant theorem it is polynomial of degree at most four in the pairwise scalar products. Rotation invariance suffices since a reflection on the orthogonal complement of three vectors fixes them and reverses orientation. Restricting $n^2=(n')^2=1$ leaves the indicated four variables by an affine substitution. Evaluate at $A=B=D=0$ by (3), then subtract that polynomial and collect factors. Equality initially on $-1<t<1$ extends to both endpoints by polynomiality.

[Checks](checks/check_bfss_transfer_residue.py) test the complex simultaneous equations, the transport product, both spin characters and the degree bound after substitution.
