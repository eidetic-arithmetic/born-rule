# The exact obstruction at two through five outputs

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

**Global conclusion.** The [trace and lattice construction](five-or-six.md#the-classification) and then the [joint rotation theorem](four-or-six.md#the-output-theorem) give four outputs for every passing order. Failure gives exactly six.

26 December 2026 · [The scalar residue obstruction](2026-12-26-six-lower.md) · [Six outputs](2026-12-26-six-upper.md#the-result) · [The difference criterion](2026-12-26-difference-gates.md#the-criterion) · [Finite checks](check_four_at_two.py)

## A test modulo four

Let $\mathcal O$ be any order of a mixed cubic field $K$. Put $B=\mathcal O\otimes\mathbf Z_2$, $A=B/2B$. Write $\widetilde x$ for the cubic adjugate, characterized by the polynomial formula
$$
             \widetilde x=x^2-\operatorname{Tr}(x)x+S(x)
$$
where $S$ is the second elementary symmetric function of multiplication by $x$. We use the same formula on $B$ and its reductions. Over the field the real embedding of $\widetilde x$ is the squared marked modulus of $x$.

**Theorem.** Apply this finite test.

1. If $A$ is reduced, pass.
2. If $A$ has a two-dimensional radical whose square is zero, fail.
3. Otherwise lift a generator $t$ of $A$ as an algebra to $B$, translated so that its repeated root is zero modulo two. Write its characteristic polynomial as
   $$
                  f(T)=T^3+aT^2+2bT+2c.
   $$
   Fail exactly when $b,c$ are both even.

On failure **the exact global minimum is six**. There is a prime over two at which every lossless matrix with at least two inputs and at most five outputs reduces to a subpermutation. This holds even for local matrices satisfying the ordered-pair isometries. For the one-input obstruction use the [input floor](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex#L150-L158).

On passage there is already a **four-output local matrix** with the ordered-pair isometries satisfying both unit-ideal tests for a difference gate at every prime over two, jointly. In fact there exist $u,z\in B$ with
$$
            \widetilde{1+2u}+2\widetilde 1+2\widetilde z=1.          \tag{1}
$$
Use the rows
$$
        (1+u,-u),\quad (-u,1+u),\quad (1,-1),\quad(z,-z).
$$
The fixed third row supplies a joint witness against all the primes over two. The adjugate equation gives the three pairings of distinct embeddings of the active column, and the passive column is $(1,1,0,0)^t$ in sum and difference coordinates. In particular the test is independent of the lift and generator.

The difference gate here gives a local construction. In a global construction the difference coefficient used as a unit at two must be allowed to move. The literal coefficient $1$ in (1) is impossible at the marked place by positivity.

For example take $K=\mathbf Q(\sqrt[3]2)$, $\beta=\sqrt[3]4$. Every order $\mathbf Z[m\beta]$ with $m$ positive and odd fails by $f(T)=T^3-4m^3$. None lies in $\mathbf Z+2\mathcal O_K$, since $N((m\beta-r)/2)=(4m^3-r^3)/8$ is never integral for integer $r$. This yields infinitely many further exact minima of six, with indices $m^3$ in $\mathbf Z[\beta]$.

## Why failure forces six

The nonreduced three-dimensional algebras over $\mathbf F_2$ have just three possibilities here. Decompose into local factors and use that the dimension of each radical layer is a multiple of the residue degree. A nontrivial factor of length two has residue field $\mathbf F_2$ and is the dual numbers. The remaining line is $\mathbf F_2$, so use the generator $(\epsilon,1)$ with $\epsilon^2=0$. A local algebra of length three has square-zero radical or a radical generator with nonzero square, in the latter case giving $\mathbf F_2[T]/T^3$. In the two monogenic cases $1,t,t^2$ lift to an integral basis at two by their determinant.

Suppose first the radical is two-dimensional and square-zero. Lift a basis of the radical to $p,q\in B$, so $p^2,pq,q^2\in 2B$. Their constant coefficients in the basis $1,p,q$ are divisible by four. Indeed expanding $(p^2)q=p(pq)$ modulo $4B$ leaves only the constant terms of $p^2,pq$ multiplying $q,p$, and the second identity $(pq)q=p(q^2)$ finishes the claim. Thus $1,p/2,q/2$ span a ring finite over $\mathbf Z_2$, hence contained in the maximal order locally. This gives $\mathcal O\subset\mathbf Z+2\mathcal O_K$ and the [three-conjugate calculation](2026-12-26-six-lower.md#three-conjugates-give-a-congruence-modulo-four) applies.

Now take a monogenic failure. Modulo four we have
$$
                  f(T)=T^2(T+a).
$$
For $x=r+pt+qt^2$ evaluation at $-a$ gives
$$
                   (\widetilde x)(-a)=r^2\pmod4.                 \tag{2}
$$
Indeed on the quotient by $t^2$ multiplication by $x$ has two diagonal entries $r$, and on the free rank-one ideal $(t^2)$ it acts by $x(-a)$. Its characteristic polynomial is $(X-r)^2(X-x(-a))$. Substitution into the adjugate formula gives (2), even when the factors are not coprime.

For any column $(x_i)$ the ordered-pair identities imply $\sum_i\widetilde x_i=1$, by evaluating at the three embeddings and using the other two in each case. By (2) the weight at the prime $t=0\bmod2$ is one modulo four. Two reductions coincide there, since two roots reduce to zero. Thus distinct columns are orthogonal. A weight-five column in at most five positions is all ones, impossible in the presence of another odd column. All columns are then supported at distinct single positions.

In both cases the [minimum-valuation probability](2026-12-26-six-lower.md#the-surviving-probability-law) is preserved. The [six-output construction](2026-12-26-six-upper.md#the-result) supplies the matching upper bound.

## Lifting a single unit row

Write $L(x)=\operatorname{Tr}(x)-x$. Expanding (1) and cancelling two leaves
$$
             F(u,z)=L(u)+2\widetilde u+1+\widetilde z=0.         \tag{3}
$$
Modulo two, $L$ has kernel the scalars and image the trace-zero plane, since the trace of one is odd.

If $A$ is reduced it is étale. Choose a nonscalar $\bar z$ in $A$ with $S(\bar z)=1$. For $\mathbf F_2^3$ use $(1,1,0)$, for $\mathbf F_2\times\mathbf F_4$ use $(0,1)$ and for $\mathbf F_8$ take a root of $T^3+T+1$. Then $1+\widetilde{\bar z}$ has trace zero, giving $\bar u$ solving (3). The derivative in $u$ covers the trace-zero plane. The trace of the derivative in $z$ is
$$
       dS_{\bar z}(v)=\operatorname{Tr}(\bar z)\operatorname{Tr}(v)
                                    -\operatorname{Tr}(\bar z v),
$$
a nonzero functional by nondegeneracy of the trace pairing and nonscalarity. Hensel lifting now gives (3).

In the monogenic case of step 3 write $z=1+xt+yt^2$, $x,y\in\{0,1\}$. Modulo two the three roots are $0,0,a$, so $S(v)=v(0)^2$ for every $v\in A$. In particular $1+\widetilde z$ has trace zero modulo two. Choose
$$
                     u=1+\widetilde z\bmod 2B .
$$
This solves (3) modulo two and has $u(0)=a(x+y)$ modulo two, by evaluating the two complementary factors of $z$ at the other roots. It remains to inspect
$$
   \tfrac12\operatorname{Tr}F(u,z)=
                \operatorname{Tr}u+S(u)+(3+S(z))/2 .
$$
The two root identities
$$
 \begin{split}
     \operatorname{Tr}(xt+yt^2)&=-ax+(a^2-4b)y,\\
     S(xt+yt^2)&=2b x^2+(-2ab+6c)xy+(4b^2-4ac)y^2
 \end{split}
$$
follow by expanding the symmetric functions. Thus
$$
         \tfrac12\operatorname{Tr}F(u,z)
              \equiv 1+bx+(ab+c)xy\pmod2.                       \tag{4}
$$
Take $x=1$ and $y=0$ if $b$ is odd, $y=1$ otherwise. This kills (4) in every passing case.

For clarity, the half-trace can be lifted integrally with $z$ held fixed. Take as three equations the coefficients of $t,t^2$ in $F$ and the half-trace just displayed. They are polynomials over $\mathbf Z_2$ in the three coordinates of $u$. The first two derivatives modulo two read the two nonconstant coordinates. On the remaining scalar direction $1$ the derivative of the last equation is $3+2\operatorname{Tr}u$, odd. The Jacobian is invertible, giving a simultaneous lift. Vanishing of all three equations implies $F=0$. This proves the theorem. $\square$
