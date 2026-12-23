# Single transfer poles in the five-particle Ward equations

The sixteen equations detect the **order** of a pole even at a null transfer where the rank of the spectator pencil drops by half. We prove this in the graded spin space of the [production formula](BFSS-Full-Production.md#1-formula). The lemma extends the [degree bound on a ray](BFSS-Many-Center-Division.md#lemma-2-degree-along-a-ray-in-the-shell) to equations modulo a power of a quadratic form.

## 1. An identity for the coefficients

Complexify all spaces, with the bilinear dot product. Write $n$ for the incident relative momentum and $(p,r)$ for the two Jacobi momenta in the final state. Allow all scales on
$$
                    H=p^2+r^2-n^2=0.
$$
Use symmetric Clifford matrices $\gamma(x)$ on the sixteen-dimensional label space with $\gamma(x)^2=x^2$. Write $D_v(x)=\theta(\gamma(x)v)$ with $\{\theta(u),\theta(v)\}=u\cdot v$. The two final copies of $\theta$ anticommute. On homogeneous spin maps use the odd operator
$$
 W_v(p,r,n)M=(D^{(1)}_v(p)+D^{(2)}_v(r))M
                  -(-1)^{|M|}M D_v(n).
$$
On even maps its kernel is the Ward equation. The parity sign on intermediate maps gives
$$
 \{W_u(p,r,n),W_v(p',r',n')\}
   =u^t\big(\gamma(p)\gamma(p')+\gamma(r)\gamma(r')
                 -\gamma(n)\gamma(n')\big)v\,1.                 \tag{1}
$$

### Lemma 1. Pfaffians over a quotient ring

Take any affine line in the shell and write the charge operators on it as $A_i+t B_i$ in a basis of labels. The two families separately anticommute and $K_{ij}=\{A_i,B_j\}$ is scalar and skew by (1). If $(A_i+tB_i)M(t)=0$ for every $i$, then for every ordered list $I=(i_1,\ldots,i_{2h})$ of distinct indices,
$$
          A_{i_1}\cdots A_{i_{2h}} [t^h]M(t)
             =(-1)^h\operatorname{Pf}(K_I) M(0).                \tag{2}
$$
This holds over any commutative complex algebra, including a ring modulo $Q^d$.

**Proof.** Replace each $A_i$ on the left of the product acting on $M(t)$ by $(A_i+tB_i)-tB_i$. Move the parenthesized factors to the right, where they annihilate $M(t)$. Each must contract with a later $-tB_j$ at cost $-tK_{ij}$. A term with fewer than $h$ factors $-tB_j$ vanishes. At exactly $h$ such factors all indices pair off. The signs from moving the operators are precisely the permutation signs of the pairings with earlier index first in each pair, so this coefficient is the displayed Pfaffian. No division was used. $\square$

Over a field, if $M(0)\ne0$, a rank $2h$ pairing forces degree at least $h$ along the line. Over a quotient by $Q^d$, a Pfaffian of order less than $d$ gives the same conclusion whenever at least one component of $M(0)$ is a unit.

## 2. Removal of a direct transfer

Put $q=p-n$, $Q=q^2$ and
$$
              S=\mathbb C[q,n,r]/(Q+2n\cdot q+r^2).
$$
The ring $S$ is a domain and $Q$ is prime in it. Indeed the shell polynomial, also after reduction modulo $Q$, is monic in $r_9$ and irreducible over the fraction field of the corresponding coefficient ring in $q,n$ when viewed as a polynomial in all nine $r$ variables. Its quadratic part in $r$ has rank nine. Monic division embeds each quotient in the corresponding quotient over that field. Here $\mathbb C[q]/(Q)$ is a domain by the same rank argument.

By **spectator degree** we mean the degree in $t$ along
$$
       (p,r,n)\longmapsto(p+t a,r,n+t a),\qquad a\cdot q=0.     \tag{3}
$$
A bound on generic such lines suffices. It is intrinsic on the shell. Multiplying or dividing by $Q$ leaves it unchanged away from the divisor.

### Theorem 2. The direct transfer

Let $M$ be a finite sum
$$
 M=\sum_{e=0,1}\sum_{j\ge0} Q^{e/2}(\log Q)^j M_{ej},
                  \qquad M_{ej}\in S[Q^{-1}]\otimes\mathrm{Hom}.
                                                                    \tag{4}
$$
Assume the rational part $M_{00}$ has total momentum degree two by homogeneity, and that all the coefficients have spectator degree at most five. Assume for every label that $W_v M$ extends as a single-valued regular germ across the generic point of $Q=0$. Then all terms with $(e,j)\ne(0,0)$ vanish, and $M_{00}$ is a homogeneous quadratic polynomial on the shell.

The same conclusion holds with the following weaker degree hypothesis. The branch and logarithmic coefficients may have spectator degree up to seven. For the rational term it suffices that its sixth and higher coefficients along (3) are regular at $Q=0$.

**Proof.** First go twice around a smooth point of $Q=0$. This adds $4\pi i$ to $\log Q$ and preserves the square root. Iterating gives a polynomial in the winding number which is constant. A single turn separates the two signs of the square root. Hence $W_v M_{ej}=0$ for every $(e,j)\ne(0,0)$ by rational continuation. On (3), $K=\gamma(q)\gamma(a)$ is invertible at generic $Q\ne0$ for $a^2\ne0$. Formula (2) with $h=8$ excludes every such coefficient.

Write $M_{00}=N/Q^d$ with $d\ge0$ minimal. We can take $N$ homogeneous of degree $2+2d$ since the shell ideal is homogeneous. Suppose $d>0$. At least one entry of $N$ is nonzero modulo $Q$, and
$$
                             W_v N=0\bmod Q^d.                    \tag{5}
$$
Indeed $W_vM_{00}$ is regular at the generic point and its only possible denominator is a power of the prime $Q$. The assertion follows by successive prime division in $S$. We give two different lines for testing (5).

**The first two orders.** At a generic point of $Q=0$ take $q\ne0$, $r^2\ne0$, and choose
$$
       y^2=0,\quad r\cdot y=0,\quad q\cdot y\ne0,\qquad
       a\perp q,r,y,\quad a^2\ne0 .
$$
Such $y$ exist since null vectors span $r^\perp$ and $q$ is not proportional to $r$. The space spanned by $q,r,y$ has Gram determinant $-r^2(q\cdot y)^2$. Along
$$
                 (p+t a,\ r+t y,\ n+t a)
$$
both the shell and $q$ are fixed. The pairing is
$$
                     K=\gamma(q)\gamma(a)+\gamma(r)\gamma(y).
$$
It is invertible. The squares of the two summands vanish and their anticommutator is twice the Clifford image of $q\wedge a\wedge r\wedge y$. Indeed the scalar contraction vanishes since $a$ is perpendicular to $r,y$ and the bivector terms cancel. The four-plane is nondegenerate, so its volume element is invertible, as seen in an orthogonal basis. Applying (2) modulo $Q$ gives $2+2d\ge8$. This excludes $d=1,2$.

**All higher orders.** Localize $S$ at the prime $(Q)$ and denote the resulting discrete valuation ring by $R$. Concretely, every nonzero element is a unit times a power of $Q$ by successive division, which terminates on a nonzero polynomial by the grading. Choose a generic $a\in R^9$ with $q\cdot a=0$ and $a^2$ a unit. One can solve the linear equation using a unit component of $q$. Substitution of (3) in (5) is legitimate in $(R/Q^d)[t]$ since $Q$ stays fixed. All coefficients $[t^h]N$ for $h\ge6$ vanish modulo $Q^d$ by the degree hypothesis. Under the weaker hypothesis this follows by multiplying the regular coefficients by $Q^d$.

Here $K=\gamma(q)\gamma(a)$ has rank eight modulo $Q$. In fact the image of $\gamma(q)$ equals its kernel there, by $\gamma(q)^2=0$ and the Clifford relation with a vector dual to $q$. Also $K^2=-Qa^2\,1$, so $Q K^{-1}$ is integral. In some $R$-basis $K$ consequently has four unit skew blocks and four skew blocks of order one. To see this, split off a pair with entry of least valuation and make every other basis vector orthogonal to that pair by subtraction. The least valuation ensures that the required quotients are integral. Iterate. The residual rank gives the number of unit blocks, and integrality of $QK^{-1}$ bounds the order of every block by one.

Take the four unit blocks and two further blocks. Their Pfaffian has order two. When $d\ge3$, (2) with $h=6$ contradicts the vanishing of $[t^6]N$ modulo $Q^d$, since $N(0)$ in this pencil has a unit entry. This excludes every positive $d$. $\square$

More generally a primitive numerator satisfying (5) must have spectator degree at least
$$
                       4+\min(4,d-1).                            \tag{6}
$$
Use the four unit blocks and as many further blocks as have combined order below $d$. Using only the reduced null cone would give the lower bound four at **every** pole order.

## 3. Crossed transfers and low incident harmonics

### Proposition 3. A crossed transfer

For $q=p-c n$ with $c=-1/2$, put $Q=q^2$, $\beta=\sqrt{1-c^2}$. Use (4) on the corresponding shell. Suppose each rational coefficient, including $M_{00}$, has degree at most seven on generic lines
$$
     (p+c t a,\ r+\beta t a,\ n+t a),\qquad
                    a\perp u,\qquad u=c p+\beta r-n .
                                                                    \tag{7}
$$
If each $W_v M$ is regular as in Theorem 2, the branch and logarithmic coefficients vanish and $M_{00}$ is polynomial. The bound on $M_{00}$ can again be imposed only on its singular part, meaning that the coefficients of degree eight and higher are regular at $Q=0$.

**Proof.** These lines preserve both $q$ and the shell. The same monic division in $r$ as in Section 2 proves primality. The pairing is $\gamma(u)\gamma(a)$ and is generically invertible even modulo $Q$. Indeed $u^2$ does not vanish identically there, as seen at $q=0,\ p=c n,\ r=-\beta n$ with $n^2\ne0$. Take $a^2\ne0$. Monodromy and (2) first exclude the branch and logarithmic parts at generic transfer. For any positive minimal denominator order $d$, apply (2) to the primitive numerator modulo $Q$ on (7). The left side at $h=8$ vanishes and the right side is nonzero. $\square$

### Corollary 4. Uniqueness after removal of the other divisors

Suppose an even kernel on the real shell satisfies the sixteen Ward identities. Write it as a sum of terms of Theorem 2 or Proposition 3, each with homogeneous rational part of degree two, and a remainder polynomial in $n$ of degree at most three at fixed $(p,r)$. Allow arbitrary coefficients of this remainder in the final momenta. Use the three orthonormal spectator frames, collecting terms with the same transfer first. Then the kernel vanishes. The statement applies almost everywhere to kernels given by functions.

**Proof.** Fix generic real $(p,r)$ and complexify the incident quadric $n^2=p^2+r^2$. The Ward identity continues from its real locus off the transfer zeros since the remainder is polynomial in $n$. On this quadric each transfer square is affine linear in $n$, with nonzero linear part. Its zero set is an irreducible, generically smooth hyperplane section. The sections are distinct for generic final momenta. In different frames the spectator vectors are generically nonparallel, and in the same frame the two affine equations have different constants after normalizing their linear parts. At a generic point of each section the other terms have single-valued holomorphic germs. Thus $W_v M$ for the selected transfer extends there. The continuation can use any path from the real locus avoiding the finitely many sections, since that complement in the smooth connected complex quadric is path connected.

For precision, the monodromy argument first makes the relevant rational identities hold on each generic incident quadric. They therefore hold on the whole shell by density as the real final momenta vary. For rational poles, if a numerator failed a required division by $Q$, its nonvanishing on a dense open subset of the prime divisor would be detected on generic such sections. Indeed the divisor projects dominantly onto final momenta by the hyperplane description, and its generic fiber is irreducible. The image of a dense open subset contains a nonempty Zariski open set. These arguments also work when the real identities are known almost everywhere, by real analyticity in $n$ off the exceptional sets and density in final momenta.

Theorem 2 and Proposition 3 now leave only polynomials of degree two and the stated remainder. At fixed final momenta take a complex incident line $n+t a$ with $a\ne0$, $a^2=n\cdot a=0$. Its pairing $-\gamma(n)\gamma(a)$ has rank eight when $n^2\ne0$. Formula (2) with $h=4$ forces the value at the base point to vanish. $\square$

This corollary concerns a difference for which mixed transfer denominators and pair denominators have already been removed. Its hypotheses include the spectator degree estimates. The algebraic argument by itself makes no assertion that a particular scattering formula satisfies those estimates.
