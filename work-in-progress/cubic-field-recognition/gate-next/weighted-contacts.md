# Contact interpolation with unequal weights

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Realization on ten counters](one-on-ten.md#the-result) · [Isometric version](one-slot-interpolation.md#the-setting) · [Checks](check_one_on_ten.py)

## What can be rounded

Suppose a group acts on a set $\Omega$. For an action $g$ let $R_g f(x)=f(gx)$ on real bounded functions, in the supremum norm. We distinguish the **available** pullbacks from these permutation operators. A fixed factor on one type of letter may be irrational. This matters because only sums with nonnegative **integer** multiplicities are allowed.

Take a dihedral group $H=\langle r,t\rangle$ of order eight, $r^4=t^2=1$, $trt=r^{-1}$. The available pullbacks are

* $R_r$, $\omega R_t$ for a fixed positive real algebraic $\omega$,
* $R_{g_1},\ldots,R_{g_s}$, $s\ge1$, and one variable $R_T$ commuting with the $H$-action,
* a shift $R_A f(y)=w(y)f(Ay)$ with $A$ a permutation. Its powers have weights in $[1/B,B]$ for fixed $B\ge1$.

Here and below $R_A$ includes the weights. Put $\Gamma=\langle H,g_i,T\rangle$. The two alternatives are

1. a positive word of odd length in $g_i,T$ acts as the identity,
2. there is a character $\chi$ of $\Gamma$ with $\chi(g_i)=\chi(T)=\chi(r)=-1$.

A contact set $C$ is given. Over each $H$-orbit use eight slots
$$
                 r^i t^j y,\qquad 0\le i<4,\quad 0\le j<2 .
$$
Count slots, retaining repetitions if necessary. In each row $j$ group the slots into the two pairs of like parity in $i$. Assume **at most one row contains a whole pair in $C$**. Enlarge $C$ to $C'$ by filling every such row. This rule is intrinsic since changing the base point permutes rows and like-parity pairs. Set
$$
 S=\bigcup_{j\in\mathbb Z}A^j C',\qquad
 F_*=\{y: gy\in S\text{ for some }1\ne g\in\Gamma\}.
$$
Assume at most three indices $j\in\mathbb Z$ on every orbit $A^j y$ meet $C'\cup F_*$. These bounds must hold uniformly in $T$.

**Lemma.** There is a fixed sum $\mathcal P$ of available words with nonnegative integer multiplicities, including the identity. The only variable occurs as **one summand** $R_T$ with coefficient one. In case 1 the operator is invertible on bounded functions, with inverse preserving every finite-dimensional invariant subspace of the operator. In case 2 there is a bounded nonnegative $a$, zero on $C'$, strictly positive off $C'$, such that $\mathcal P a=\mathcal P1$. The sum is effective from $s,B,\omega$.

## Completing the rows

Use the three projections
$$
 P=\tfrac14\sum_{i=0}^3 R_{r^i},\qquad
 E=\tfrac14\sum_{i=0}^3(-1)^i R_{r^i},\qquad
 F=\tfrac12(I+R_t)P .
$$
Thus $F$ averages all eight positions. The three **complementary** projections are $E,F,D=I-E-F$. Each commutes with $R_T$.

Write $J_*$ for restriction to $C'$, $\tilde u$ for extension by zero, and $\mathcal U$ for the bounded data on $C'$ with alternating sum zero in every full row. For $u\in\mathcal U$ the operator
$$
                  D_* u=J_*D\tilde u
$$
acts on $\mathcal U$, is invertible there with a uniform bound and satisfies
$$
                1-D\widetilde{D_*^{-1}1}\ \ge\ 2/3
                                  \qquad\text{off }C'.              \tag{1}
$$

Indeed work on the eight slots with the counting inner product. $D$ is an orthogonal projection, so $D_*u=0$ implies $\tilde u\in\operatorname{im}(E+F)$. The latter functions have a common constant and a separate alternating part in each row. At least one row misses both an even and an odd slot. This forces the constant to vanish, and all remaining alternating parts must vanish by either a missing slot or the full-row condition. This proves bijectivity in finite dimensions and there are only finitely many patterns. When slots coincide we may work throughout in the subspace of consistent functions. The projections preserve this subspace, and the injectivity argument there still applies.

For (1) let $z=1-D\widetilde{D_*^{-1}1}$. It vanishes on $C'$, sums to eight on the eight slots and has equal sums on the two parities of each row. On the missing slots it is a common constant $a_0$ plus a row-dependent alternating term. In a nonfull row with $u_0,u_1$ missing even and odd slots, both counts are in $\{1,2\}$. Hence on the missing slots of parity $i$ its value is $2a_0u_{1-i}/(u_0+u_1)$. This row contributes $4a_0u_0u_1/(u_0+u_1)$. Summing gives $a_0\ge1$ and the asserted lower bound.

## The operator

We need an exact quotient detecting the odd word. The rest of the operator will only need to approximate $D$ in its effect on contact data. Choose
$$
 L=\tfrac1J\sum_{i=1}^J R_A^{2^i},\qquad
 \widehat F=\tfrac12(I+zR_t)P,\qquad
 \widehat D=I-E-\widehat F ,
$$
with $J\ge18$ and $z>0$ close to one, a rational multiple of $\omega$. For $b>0$, $d=1+bs$ use
$$
 \begin{split}
 \mathcal P ={}& dI+R_T+
       b\sum_{i=1}^s(E R_{g_i} E+2\widehat F R_{g_i}P)\\
       &+ c(\widehat D L E+8\widehat F L P)+N\widehat F .           \tag{2}
 \end{split}
$$
After grouping identical **formal** words this has nonnegative rational coefficients in available pullbacks for rational $b,c,N>0$. In each group term the two rotations flanking $R_{g_i}$ contribute a signed $1/16$ and a positive $1/16$. All terms with a reflection come from the positive summand. In the shift term the left rotation coefficients of $\widehat D$ have absolute value at most $5/8$, and the left reflection coefficients have magnitude $z/8$. They are dominated by the corresponding $1$ and $z$ of $8\widehat F$, since the right coefficients have the same absolute values in $P,E$. Every reflection coefficient loses the factor $\omega$ upon passing to the available word, leaving the rational $z/\omega$ in its place.

In $\operatorname{im} E\oplus\ker E$ the upper right block vanishes **exactly** for every $z$, since $E\widehat F=E\widehat D=0$. The first diagonal block is
$$
           dI+R_T+b\sum E R_{g_i} E .
$$
In case 1 it is invertible by the [positive identity term](one-slot-interpolation.md#the-odd-word). Explicitly, on the whole space $M=(R_T+b\sum E R_{g_i}E)/d$ commutes with $E$ and has formal absolute weights summing to one. For an odd identity word of length $k$, choose the identity rotation on both sides of each fixed letter in the corresponding reversed product. It contributes $\eta I$ with $\eta>0$ in $M^k$, so $\|M^k-\eta I\|\le1-\eta$. This inverts $I+M^k$ and hence $I+M$.

## An inverse with a uniform error bound

Write $S_z$ for the restriction of $\mathcal P/d$ to $\ker E$. For any $\epsilon>0$ one may choose the parameters, with $J$ already fixed, so all multiplicities are integral and
$$
             S_z\text{ is invertible},\qquad
             \|S_z^{-1}\widehat D-D\|<\epsilon,\qquad
             d/c<\epsilon .                                         \tag{3}
$$
Here the middle norm is on maps from all bounded functions to $\ker E$. The point is to do the rounding independently of the length of the first odd word.

Choose positive integers $q,\ell$ and put $c=qbs$, $N=\ell bs$. As $b\to\infty$, $z\to1$, the operator on $\ker E$ differs by a quantity tending uniformly to zero from
$$
 S_\infty=I+F(H_0+\ell I),\qquad
 H_0=(2/s)\sum R_{g_i}P+8qLP,\qquad \|H_0\|\le H=2+8qB .
$$
In fact the difference is bounded by
$$
          (1+H+\ell)/d+|z-1|(H+\ell)/2 .
$$
First take $q>2/\epsilon$. For $1+\ell>H$ the equation $S_\infty x=y$ gives $Dx=Dy$ and
$$
        ((1+\ell)I+F H_0)Fx=Fy-F H_0 Dy .
$$
Thus $\|S_\infty^{-1}\|\le3+(1+3H)/(1+\ell-H)$ and
$\|S_\infty^{-1}D-D\|\le3H/(1+\ell-H)$. Take $\ell$ large enough that the latter bound is below $\epsilon/2$. Now approximate $1/\omega$ by the positive rational $z/\omega$, and finally increase the integer $b$ through multiples clearing every fixed denominator in (2). The displayed difference estimate, $\|\widehat D-D\|\le|z-1|/2$ and the geometric series for the inverse give (3) effectively.

This proves invertibility in case 1 by triangularity. Injectivity on any finite-dimensional invariant subspace implies surjectivity there.

## Exact contact correction

In case 2 take the [differences-of-powers interpolation](one-slot-interpolation.md#isolating-a-contact-by-differences-of-powers-of-two) on $C'$ with **one extra exclusion**. For $y\in C'$ retain candidates $A^{2^i}y$ outside $C'\cup F_*$ with a unique representation as such a shift from $C'$. At most three indices meet $C'\cup F_*$. Other representations use nonzero differences $2^i-2^j$, distinct by sign and two-adic valuation, costing at most three more indices. The surviving $m_y\ge J/2$ candidates have trivial $\Gamma$-stabilizer and their orbits meet $S$ only there. On them prescribe
$$
        Vu(A^{2^i}y)=J u(y)/(m_y w_{2^i}(y)),
           \qquad R_A^k f(y)=w_k(y)f(A^k y).
$$
Extend by $\chi$ on these orbits, by zero elsewhere. We get
$$
 \|V\|\le2B,\qquad J_* V=0,\qquad
                 \|LVu-\tilde u\|\le(12B^2/J)\|u\|.
$$
Indeed $LVu=u$ on $C'$. Off $C'$ a nonzero term uses a retained candidate or a point of $F_*$. The former needs a nonzero difference giving a contact, the latter a direct visit. Each costs at most three indices. The extra exclusion gives $J_*V=0$ even on full rows.

Now $V$ takes values in $\operatorname{im}E$, killed by the first diagonal block, as $R_{g_i}V=R_T V=-V$. On $\mathcal U$ put
$$
                Y=S_z^{-1}\widehat D L V-(d/c)V .
$$
Equation (2) gives $\mathcal P Y=0$ exactly. Further, $J_*Y$ maps $\mathcal U$ to itself because the first term is in $\ker E$ and the second vanishes on $C'$.
We have
$$
          \|Yu-D\tilde u\|
             \le (2B^2\epsilon+2B\epsilon+36B^2/J)\|u\|.
$$
Choose $J$ large and then $\epsilon$ small enough that this bound on the operator norm is $\rho<1/(100K^2)$, with $K\ge1$ bounding $\|D_*^{-1}\|$ from the finitely many patterns. For instance one can compute the inverse on the full eight-slot model restricted by the alternating equations, using rational row operations, and restrict to consistent data as above.

Thus $u=(J_*Y)^{-1}1$ exists, $\|u\|\le2K$ and $\|u-D_*^{-1}1\|\le2K^2\rho$. Subtract $Yu$ from 1. The result is zero on $C'$, and differs from (1) by at most $2K\rho+6K^2\rho$ everywhere. This gives strict positivity off $C'$ and proves the lemma.

The two exact conditions were the vanishing of the upper right block and the alternating sum condition on every full row. Rounding an operator that only approximately detects odd words would instead require an error bound depending on the input word problem.
