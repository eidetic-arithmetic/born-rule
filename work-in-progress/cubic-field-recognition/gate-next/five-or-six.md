# Which cubic orders require six outputs?

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [The local test](four-at-two.md#a-test-modulo-four) · [The odd-discriminant case](2026-12-26-odd.md#the-gate) · [The general menu test](2026-12-26-all-menus.md#a-decision-procedure) · [Checks](check_five_or_six.py)

## The classification

Let $\mathcal O$ be any order of a cubic field $K$ with a real place $\sigma$ and a nonreal place $\tau$. Use the minimum output count for a single integer gate forcing the scalar Born law on lists, with the [stated axioms](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex#L91-L123).

**Theorem.** The following are equivalent.

* The minimum output count is six.
* The [test modulo four](four-at-two.md#a-test-modulo-four) fails.
* There is a prime over two at which **every** lossless integer matrix with at least two inputs and at most five outputs reduces to a subpermutation.

In every other case at most five outputs suffice, already with two inputs. The upper bounds also force the law on the field and the density-matrix rule on all coordinate-root arrays. This decides the worst case from the order alone. The subsequent [joint rotation theorem](four-or-six.md#the-output-theorem) gives four outputs on the entire passing side. Five is never the minimum.

The implication from failure and the prime obstruction were proved [locally](four-at-two.md#why-failure-forces-six), with the [universal upper bound](2026-12-26-six-upper.md#the-result). At odd discriminant [five primitive rows](2026-12-26-odd.md#the-gate) suffice. We prove the missing implication for all passing orders of even discriminant.

The output shape used below is
$$
            R=(a',z),\qquad a'+3z=w,\qquad
           w\text{ a signed permutation of }(1,1,2,2,0)^t.       \tag{1}
$$
The two rows with $|w_i|=1$ must be the two selected rows in any [simultaneous residue obstruction](2026-12-26-all-menus.md#a-decision-procedure). The rows with $|w_i|=2$ can vanish only above two. A single simple root and a repeated root can give *different* vanishing rows. To handle this we shall arrange that the two roots prescribe opposite selections.

## Choosing the order and a trace pairing

Take a lift $t\in\mathcal O$ as in step 3 of the local test. The characteristic polynomial has the form $T^3+aT^2+2bT+2c$. We may work in a power suborder $B=\mathbf Z[\beta]$ with
$$
           f(T)=T^3+aT^2+2bT+2c,\qquad b\text{ odd},              \tag{2}
$$
reusing the coefficient names. Indeed if $b$ was even then $c$ was odd and we take $\beta=t+t^2$. The second symmetric coefficient is
$$
       2b-2ab+6c+4b^2-4ac\equiv 2\bmod4,
$$
and the norm is even. The element has degree three since a rational value of $t+t^2$ would make $t$ quadratic or rational. Otherwise take $\beta=t$. We need only force the rule using coefficients in this suborder. All primes of a larger order restrict to primes here and the residue tests agree by lying over.

Set $v=(1,\beta,\beta^2)^t$ and $e=(1,0,0)^t$. Write $[x]_2$ for the last power-basis coefficient of $x\in K$. The symmetric matrix of $\operatorname{Tr}(xy/f'(\beta))=[xy]_2$ on the basis is integral unimodular of determinant $-1$, by interpolation at the roots of $f$. Its inverse is
$$
                   H_*=\begin{pmatrix}
                        2b&a&1\\a&1&0\\1&0&0
                       \end{pmatrix}.                             \tag{3}
$$

### One prime of degree one

Choose $\alpha\in B$ generating a prime of the maximal order of norm $\ell>5$, with $\ell\nmid\operatorname{disc}(f)$, $\sigma\alpha>0$ and
$$
 \begin{split}
 \alpha^{-1}&\equiv r+2\beta^2\bmod8B_2,\qquad r\text{ odd},\\
 N(\alpha)&=\ell\equiv3\bmod8,\qquad
 [\alpha^{-1}]_2\not\equiv0\bmod5 .
 \end{split}                                                     \tag{4}
$$
Here $B_p=B\otimes\mathbf Z_p$. Choose $r$ so that $N(r+2\beta^2)=3\bmod8$. Its derivative in $r$ is odd at $1$ and Hensel lifting supplies this choice. The inverse norm is again three modulo eight. At five prescribe $\alpha^{-1}=1+j\beta^2\bmod 5B_5$ for a nonzero $j\bmod5$ making this a unit. Its norm polynomial in $j$ has constant term one and degree at most three, leaving at least one choice.

For precision, choose a positive-at-$\sigma$ representative $\theta\in B$ of these classes for $\alpha$ by CRT, a unit also at all other primes dividing the index $[\mathcal O_K:B]$. Put $m_0=40[\mathcal O_K:B]$. Use the prime ideal theorem in ray classes for the modulus $m_0\mathcal O_K$ and the real place. The class of $(\theta)$ contains infinitely many degree-one primes, since the primes of larger degree have density zero by norm. Remove the finitely many unwanted primes. For such a prime we have a generator $\alpha=\theta\gamma$ with $\gamma$ positive at $\sigma$ and congruent to one at the finite modulus. Thus $\alpha-\theta\in m_0\mathcal O_K\subseteq40B$. This justifies (4), including integrality in the power order.

### The inverse trace matrix

Choose a unit $\epsilon\in B^\times$ with $\sigma\epsilon>1$, $\epsilon\equiv1\bmod40 B$. For exponents $j>0$ put
$$
   \lambda=\alpha\epsilon^{2j},\quad
   g=1/(\lambda f'(\beta)),\quad C=\operatorname{Tr}(g vv^t),\quad
   H=C^{-1},\quad W=-C_{00}=-[\lambda^{-1}]_2,\quad A=\ell W.
$$
By the unit theorem and [rotation at the complex place](2026-12-26-six-upper.md#a-trace-matrix-with-one-large-negative-value), $W$ is positive and arbitrarily large along a subsequence. Indeed no power of the unit can have real marked embedding, and $|\tau\epsilon^{-2}|>1$. We work on that subsequence.

Multiplication by $\lambda$ on the power basis has integral matrix $M_\lambda$ on coefficient columns. Thus $H=M_\lambda H_*$ is integral, of determinant $-\ell$, and the real signature of $H$ is $(2,1)$ since $\sigma g>0$. By (4),
$$
               W\equiv6\bmod8,\qquad 5\nmid A,\qquad
           H\equiv H_*\bmod2,\qquad H_{00}\equiv2\bmod4 .         \tag{5}
$$
For the last congruence $H_{00}$ is the constant term of $\lambda(\beta^2+a\beta+2b)$. The constant term of $\lambda$ is odd, the other two coefficients even, and $\beta(\beta^2+a\beta+2b)=-2c$. Also $A$ is integral since $\ell/\lambda\in B$, and prime to $\ell$. Locally at $\ell$, the unique degree-one component supporting $\alpha$ contributes a pole of order one to $\operatorname{Tr}g$ and all other terms are integral.

## Two uses of the Hasse invariant

At two diagonalize $H$ over $\mathbf Z_2$ into odd units. This is possible by splitting an odd line and, if its complement is even, adding a primitive vector of that complement to the line generator and splitting again. A vector in the complement pairing to a unit with the added vector now projects to a vector of odd norm. The form is odd by (3).

The two vectors $e,Ce$ have norms $H_{00},-W$ for $H$, both two modulo four, and pairing one. Thus in the diagonal basis they have two odd coordinates each and share precisely one. On each support the diagonal units agree modulo four, so all three agree. Their product is $-\ell=1\bmod4$ up to a unit square. All are therefore one modulo four. This gives two facts.

* The Hasse invariant (product of the Hilbert symbols of distinct diagonal pairs) is $+1$ at two. It is $+1$ also at infinity by signature and at every odd prime other than $\ell$ by unimodularity. Reciprocity gives $+1$ at $\ell$ as well.
* A characteristic vector modulo two for $H$ has all three coordinates odd in the diagonal basis. Its norm is **seven modulo eight**. Indeed each unit is one or five modulo eight, with product $-\ell\equiv5\bmod8$.

At $\ell$ split off the vector $1$ of norm $-A/\ell$ for the inverse form $C$. This leaves an integral unimodular binary form there, since the only pole is on one degree-one factor and the projection off $1$ cancels that pole. More explicitly, in the orthogonal product of that factor and the other factors, any integral vector on the latter can be made perpendicular to $1$ by adding an element of $\ell\mathbf Z_\ell$ on the first. On this complement the form modulo $\ell$ is the unaltered unimodular form on the other factors. Its determinant class is $1/A$ since $\det C=-1/\ell$. The two forms $H,C$ are rationally isometric, so
$$
                       1=(-A/\ell,1/A)_\ell
                         =\left(\frac A\ell\right).               \tag{6}
$$

## Three squares with fixed coefficients

We need the following representation for all sufficiently large $A$ above,
$$
                A=4X^2+4\ell Y^2+10\ell Z^2 ,
                   \qquad X,Y,Z\in\mathbf Z .                    \tag{7}
$$
It forces $Z$ odd since the first two terms vanish modulo four and $A\equiv2\bmod4$. Put
$$
                n=Z^2,\qquad D=W-10n=\frac4\ell(X^2+\ell Y^2).
$$
Here $D>0$, $v_2(D)=2$ by (5), and $D$ is a norm from $\mathbf Q(\sqrt{-\ell})$, since $\ell$ is itself a norm.

We give the genus details for (7), as the coefficient $\ell$ has an extra local condition. Work with the fixed lattice $L=\langle4,4\ell,10\ell\rangle$.

* At two take $Z=1$. Then $(A-10\ell)/4$ is an odd unit. The integral binary form $X^2+\ell Y^2$ represents every such unit since $\ell\equiv3\bmod8$. Take one coordinate odd, the other zero or two, and lift the odd square root.
* At $\ell$ use (6) in the first coordinate. At five the binary part is unimodular and represents every unit, by the finite field norm and Hensel lifting. At all other odd primes the lattice is unimodular isotropic.
* At the only possibly anisotropic finite primes $2,5,\ell$ the valuations of $A$ are bounded by one. At every odd prime proper integral rotations have all unit spinor norms. Use reflections in vectors of the unimodular binary part away from $\ell$. At $\ell$ the last two entries give $\ell$ times a unimodular binary form. Reflections in vectors of this plane of norm $\ell$ times a unit are integral, and their products again supply all unit classes.
* At two reflect in the first two basis vectors and the sum of the first with twice the second. The binary plane is four times unimodular, so the reflections are integral. Pairing with the first gives the classes of $\ell$ and $1+4\ell$, generating all unit classes.

These unit norms give one spinor genus over $\mathbf Q$, also for every scaled lattice $pL$, by the [idele argument](2026-12-26-ternary.md#the-representation). Apply [Schulze-Pillot, Corollary 5.6](https://www.math.uni-sb.de/ag/schulze/Preprints/talca_survey.pdf#page=14) with the fixed lattice and $r=2$, since none of the relevant squares $p^2$ divide $A$. Neither spinor exception can occur. This proves (7) and requires no effective threshold. Choose one such large $A$.

## Five integral coordinates with a primitive span at two

Use the integral matrix
$$
           J=\begin{pmatrix}
               10&3e^t\\3e&ee^t+nH
              \end{pmatrix},\qquad
                     \det J=n^2\ell D.                            \tag{8}
$$
We will realize it as the Gram of four columns $(w,Z_*)$ in $\mathbf Z^5$, **independent modulo two**.

First, eliminating the upper or lower block of
$\left(\begin{smallmatrix}nH&e\\e^t&-10\end{smallmatrix}\right)$ gives
$$
 J\oplus\langle-10\rangle
        \simeq\langle10\rangle\oplus nH\oplus\langle D/n\rangle
                        \quad\text{over }\mathbf Q.
$$
The determinant in (8) follows as well. Since $n$ is a square, to see that $J\oplus\langle\ell D\rangle\simeq I_5$ it suffices to show
$$
              H\oplus\langle D,\ell D\rangle
                         \simeq I_4\oplus\langle-1\rangle .
$$
Indeed rescale a hyperbolic plane and use $\langle10,10\rangle\simeq I_2$. The latter five-dimensional comparison has matching signatures and determinant classes. The extra binary Hasse factor is $(D,-\ell)_p=1$ by the norm property, and the cross factor is $(-\ell,\ell)_p=1$. Thus the comparison follows by Hasse–Minkowski and the invariant calculation above.

In the resulting rational five-space take the column lattice for $J$. At two the lower ternary block $J_0=ee^t+nH$ has
$$
                  \det J_0=-\ell n^2(n-W)\equiv3\bmod4.
$$
Split it off integrally, leaving a vector $p$ of norm $4u$ for a two-adic unit $u$. In the orthogonal line to the four-space take $q$ of norm $4u\det J_0$. This is possible since that norm is $\det J$, the square class of the line. Adjoin $(p+q)/4$ to the two orthogonal lines generated by $p,q$. This gives an integral unimodular plane, since $1+\det J_0=0\bmod4$ and the index is four. The vector $p$ is primitive in it, as $p=4((p+q)/4)-q$ in the indicated basis. With $J_0$ we have the required local self-dual lattice containing the four columns primitively.

At every odd prime take a self-dual integral lattice containing the columns by the [integral enlargement argument](2026-12-26-six-upper.md#representing-the-gram-matrix). Use the standard lattice at almost all primes. These lattices and the one at two give a single rational lattice with the prescribed localizations by intersection, or CRT in a common finite-index enlargement. It is integral positive unimodular, hence has an orthonormal basis by the norm-one argument in the same lemma. This proves the claim after (8).

## Moving the support

Put $z=Z_*v$. We have $w^tw=10$, $w^t z=3$ and $s(z)^t t(z)=1$ for distinct embeddings $s,t$, since inverting
$C=\sum_s s(g)s(v)s(v)^t$ gives $s(v)^t H t(v)=0$. Hence $R=(w-3z,z)$ has the ordered-pair identities. We may act by any common rational orthogonal transformation preserving integrality of these columns. The congruences coming from their Gram remain true.

Call the two odd positions of $w$ the heads and the other three the tail. At the repeated root zero of (2) the reduction of $z$ is given by the vector $r=Z_* e$ modulo two. Its squared length is $1+nH_{00}=3\bmod4$, so it has weight three. It occupies exactly one head by $w^tr=3$. Thus it occupies **two** tail positions.

If $a$ in (2) is odd there is also a simple root one modulo two. Use $l=(1,1,1)^t$ and $s=Z_*l$ as a lift of this reduction. It occupies exactly one head. From (3) the characteristic vector of $H$ modulo two is $e+l=(0,1,1)^t$, since $H(e+l)$ equals the diagonal of $H$ there. Therefore $l$ has odd norm for $H$ but is not characteristic, and its norm is one modulo four in the odd diagonal basis above. Hence $s^ts=1+n l^t H l$ is two modulo four, so $s$ occupies one tail position.

In fact $r$ and $s$ occupy **different heads**. We have $r^t s=1+n e^tH l$ odd by (3), and
$$
                 |w+r+s|^2=26+n(e+l)^tH(e+l)\equiv1\bmod8          \tag{9}
$$
by the characteristic-vector computation. If the heads agreed then the singleton tail of $s$ would be disjoint from the two tails of $r$ by the odd pairing. Thus $w+r+s$ would have five odd entries, contradicting (9).

### One reflection suffices

Take the vector of signed four-row minors of $(w,Z_*)$. It is perpendicular to all four columns, has squared length $\det J$ by Cauchy–Binet, and is nonzero modulo two by primitivity. Its weight is therefore four. Let $j$ be its omitted position. This is a tail position since the vector is orthogonal to $w$. Also $s_j$ is even when $s$ is present, by its even weight. For any choice of signs let $d$ have entries $\pm1$ off $j$ and zero at $j$. The reflection
$$
                            I-dd^t/2                              \tag{10}
$$
is integral on all four columns.

Up to signed permutations $w$ is either $(3,1,0,0,0)^t$ or the vector in (1), by its norm. We want (1) with $s$, if present, odd at some position of modulus two in $w$.

* In the first case put $j$ last and use four plus signs. The new $w$ is $(1,-1,-2,-2,0)^t$. The last position of $s$ remains even, as required.
* In the second case there is nothing to do unless $s$ is present with its singleton tail at the zero of $w$. Then $j$ has modulus two in $w$. Permute and sign so that $w=(1,1,2,0,2)^t$, $j=5$. Use $d=(1,1,1,\pm1,0)^t$, choosing the sign so that $d^ts$ is divisible by four. The pairing is even and the sign changes it by two modulo four. The new $w$ is $(-1,-1,0,\mp2,2)^t$ and the parity of $s$ is unchanged.

The two tail positions of $r$ automatically meet the positions of modulus two in the final $w$. All the head calculations, including (9), still apply since they used only the Gram matrix.

## Forcing the rule

All surviving rows are mixed. For $w_i\ne0$, a zero first coefficient would make $z_i=w_i/3$, impossible. A zero $z_i$ would make the first coefficient a nonzero integer, of marked modulus at least one, excluding the other nonzero first coefficients. The row with $w_i=0$ is mixed or is discarded.

Apply [the menu theorem](2026-12-26-all-menus.md#a-decision-procedure). There are no pure rows. In any selection of type A the two rows with $|w_i|=1$ have to be selected, as neither can vanish modulo any prime. For each row with $|w_i|=2$ a witnessing prime must be over two. There the two selected rows read the two inputs in the order determined by the occupied head of $z$, since the two coefficients sum to one in that residue field. Thus the two witnesses must restrict to the same root of (2) by (9), also immediate when there is only one root. But at each root at least one of the two rows with $|w_i|=2$ survives. This contradicts the simultaneous requirement and proves forcing. $\square$

The construction need not know effective constants in ternary representation. Enumeration of integral matrices satisfying the mixed identities and passing the finite menu test terminates on the passing side. The proof determines exactly when this search through five outputs must be replaced by the universal six-output gate.

## Discriminant minus 556

Here is an example where the reflection is needed for the supplied columns. Let $t$ be a root of $T^3+T^2-2T+4$ and take $B=\mathbf Z[t]$. The rational root test and discriminant $-556$ give the required field and order. There are two roots modulo two, one repeated and one simple. Use (3) with
$$
             \lambda=1192003-1079082t+735318t^2.
$$
The resulting $H$ has determinant $-19$, $W=3402/19$, and $3402=4\cdot28^2+4\cdot19+10\cdot19$. In this numerical check one can use the congruences (5) directly. Taking $n=1$ gives a representation of (8) by the columns
$$
             \begin{pmatrix}
              0&-673&609&-415\\
              0&-1099&995&-678\\
              3&150&-135&92\\
              1&-447&405&-276\\
              0&-222&201&-137
             \end{pmatrix}.
$$
Apply (10) with $d=(1,0,1,1,1)^t$. The resulting $w$ and the power-basis coefficients of $z$ are
$$
           \begin{pmatrix}
              -2&-77&69&-47\\
              0&-1099&995&-678\\
              1&746&-675&460\\
              -1&149&-135&92\\
              -2&374&-339&231
           \end{pmatrix}.
$$
The two reductions of $z$ are $(1,1,0,1,0)^t$ and $(1,0,1,0,0)^t$. At either root the first row survives, and the heads have exchanged roles. The checker also verifies $\sum_i\widetilde z_i=1$ and $w^tz=3$ directly.

The exact minimum here is **four**. Three is excluded by the [coincident reductions at two](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex#L268-L303). In power coordinates take
$$
    u=(11,-10,7),\qquad d_1=(3,-3,2),\qquad d_2=(201,-182,124).
$$
Then $\widetilde{1+2u}+2\widetilde d_1+2\widetilde d_2=1$ and $N(u)=8$, $N(1+u)=64$, $N(d_2)=3$. Thus both sides of the [difference criterion](2026-12-26-difference-gates.md#the-criterion) use $d_2$, proving forcing with four outputs. The [exact checks](check_five_or_six.py) include both gates.
