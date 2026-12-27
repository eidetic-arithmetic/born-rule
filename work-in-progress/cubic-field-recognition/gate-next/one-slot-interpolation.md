# One variable summand and intersecting contact sets

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

[Realization on a common hyperplane](one-slot-hyperplane.md#the-theorem) · [Checks](check_one_slot.py)

## The setting

Let a group act by permutations on a set $\Omega$. Write $R_g f(y)=f(gy)$
for pullback, so $R_g R_h=R_{hg}$. We work on real bounded functions
in the supremum norm. There is a finite subgroup $H$ of order eight
with a nontrivial sign character $\xi$. Write $H_+=\ker\xi$. Fix a
list of group elements $g_1,\ldots,g_r$ and allow **one** additional
element $T$ to vary, commuting with $H$. The following alternatives
are the inputs to the construction.

* In case I there is a positive odd length word in the $g_i,T$ equal
  to the identity.
* In case II the group $\Gamma=\langle H,g_i,T\rangle$ has a sign
  character $\chi$ restricting to $\xi$ and taking each $g_i,T$ to $-1$.

Let $C\subseteq\Omega$ be a contact set. Assume
$$
                 \#\{h\in H_+:hy\in C\}\le3\quad (y\in\Omega).     \tag{1}
$$
Let $A$ be another permutation, independent of $T$. With
$$
 S=\bigcup_{j\in\mathbb Z} A^j C,\qquad
 F=\{z:gz\in S\text{ for some }1\ne g\in\Gamma\},
$$
assume the uniform incidence bound
$$
             \#\{j\in\mathbb Z:A^j y\in C\cup F\}\le3
                                       \quad (y\in\Omega).       \tag{2}
$$
Both bounds count indices even at repeated points. We allow a weighted
pullback $R_A^k f(y)=w_k(y)f(A^k y)$, with
$B^{-1}\le w_k(y)\le B$ for all $k,y$, with fixed $B\ge1$.
Only the shifts use weights.

**Claim.** There is a sum $\mathcal P$ of pullback words with
nonnegative integer multiplicities. The *only* occurrence of a
variable is one summand $R_T$ of coefficient one. In case I the
operator is invertible on bounded functions and its inverse preserves
every finite-dimensional subspace invariant under the individual
fixed and variable pullbacks used in the construction. In case II
there is a bounded $a\ge0$ vanishing on $C$, strictly positive off $C$,
with $\mathcal P a=\mathcal P 1$.

The idea is to encode the odd word on one subspace of functions,
then use a second subspace to set the contact values. Averaging on
a third subspace pays for every negative coefficient.

## Three projections and positive coefficients

Use the projections
$$
   P=\tfrac18\sum_{h\in H}R_h,\quad
   E=\tfrac18\sum_{h\in H}\xi(h) R_h,\quad
   D=I-P-E=I-\tfrac14\sum_{h\in H_+}R_h.
$$
They are pairwise annihilating idempotents by group averaging, of
norms at most $1,1,2$, and commute with $R_T$. Repeat each fixed
letter $b$ times with $64\mid b$ and write $d=1+br$. We assume
$r>0$. Take
$$
        L=\tfrac1J\sum_{i=1}^J R_A^{2^i}.
$$
We will choose $J,d$ sufficiently large, then $c$ sufficiently large
with $64J\mid c$, then $N$ sufficiently large with $8\mid N$.
All choices are uniform in $T$. Define
$$
\begin{split}
 \mathcal P={}&dI+R_T+
          b\sum_{i=1}^r(E R_{g_i} E+P R_{g_i} P)\\
       &\hspace{8mm}+c(D L E+8P L P)+N P.                        \tag{3}
\end{split}
$$
The coefficient for $R_hR_{g_i}R_k$ inside the parenthesis is
$(1+\xi(h)\xi(k))/64$. In $D L E+8P L P$, the coefficient at
$R_h R_A^{2^i} R_k$ is
$$
    \frac{8v_h\xi(k)+8}{64J},\qquad
    v_h=\mathbf1_{h=1}-\tfrac14\mathbf1_{h\in H_+}.
$$
Here $|v_h|\le3/4$. These identities prove positivity and integrality
after multiplication. Terms can be kept indexed even if their maps
coincide.

## The odd word

In the three subspaces in order $P,E,D$ the diagonal blocks are
$$
\begin{split}
 &(d+N)I+R_T+b\sum P R_{g_i} P+8c P L P,\\
 &dI+R_T+b\sum E R_{g_i} E,\\
 &dI+R_T .
\end{split}                                                       \tag{4}
$$
The only other block is $cDLE$ from $E$ to $D$. The first and last
diagonal blocks are invertible by geometric series when $N>8cB$
and $d>1$, since $1+br=d$.

In case I use the contraction
$$
            M=d^{-1}\left(R_T+b\sum E R_{g_i} E\right)
$$
on the **whole** space. It expands into signed pullbacks with sum of
absolute weights one, keeping all formal terms. For an odd identity
word of length $k$, in reverse order, $M^k$ has a positive identity
term of weight $\eta>0$. Simply take $h=1$ on both sides of each fixed
letter in that word. Hence $\|M^k-\eta I\|\le1-\eta$, regardless of
other signed contributions to the identity. This makes $I+M^k$
invertible. The alternating polynomial in $M$ gives an inverse of
$I+M$ since $k$ is odd. As $M$ commutes with $E$ this proves the
middle block assertion. Block substitution proves invertibility of
(3). An invariant finite-dimensional subspace is mapped into itself
injectively and hence onto itself, giving the assertion for the inverse.

## Isolating a contact by differences of powers of two

In case II we construct a bounded linear map $V$ from bounded real
data $u$ on $C$ to the $\chi$-equivariant functions on $\Omega$. Write
$\tilde u$ for zero extension. For $J\ge12$ it satisfies
$$
                \|V\|\le2B,\qquad
                \|L V u-\tilde u\|_\infty\le
                                 (12B^2/J)\|u\|_\infty.           \tag{5}
$$
For $y\in C$ use the $J$ candidates $A^{2^i}y$. Exclude any candidate
in $F$, and any represented also as $A^{2^j}y'$ for $y'\in C$
and $(j,y')\ne(i,y)$. At most three indices are lost to $F$.
For the second exclusion one needs $A^{2^i-2^j}y\in C$ with $i\ne j$.
Nonzero ordered differences of powers of two are distinct by their
sign and two-adic valuation. Thus at most three more indices are
lost by (2). In particular if $m_y$ candidates remain, $m_y\ge J/2$.

At each retained candidate prescribe
$$
             V u(A^{2^i}y)=\frac{J}{m_y w_{2^i}(y)}u(y).
$$
All such candidates are different. Since each is in $S\setminus F$,
its $\Gamma$-orbit meets $S$ only there and has trivial stabilizer.
Extend by $\chi$ on these orbits and set the remaining values to zero.
Then $L V u=u$ on $C$ exactly, with $\|Vu\|_\infty\le2B\|u\|_\infty$.
If $y\notin C$, shifted values $A^{2^i}y$ with nonzero reading are
either retained candidates or in $F$. The first possibility requires
a nonzero difference of powers giving a contact on the orbit of $y$,
so occurs at most three times, and the second at most three times.
For a retained candidate the difference has a unique representation.
For a value in $F$ use the same uniform norm bound. Thus the error is
at most $12B^2\|u\|_\infty/J$.

## Exact correction and positivity

Let $J_C$ denote restriction to $C$. The operator
$D_C u=J_C D\tilde u$ on bounded contact data is invertible with a
positive inverse of norm at most four. Indeed $I-D_C$ averages the
zero extension over the four even group elements. It has norm at most
$3/4$ by (1). In particular $1\le D_C^{-1}1\le4$.

Since $E V=V$, the function $h=Vu$ lies in the $E$ subspace and
$R_{g_i} h=R_T h=-h$. Hence it is in the kernel of the middle block
of (4). Set
$$
       Y=(I+R_T/d)^{-1}D L V-(d/c)V.
$$
Then $\mathcal P Y=0$ by (4): the first term is in the $D$ subspace
and contributes $d D L V$, cancelled by the off-diagonal block on
the second term. Also
$$
       \|Y u-D\tilde u\|_\infty
         \le \left(\frac{24B^2}{J}
                  +\frac{4B^2}{d-1}+\frac{2Bd}{c}\right)\|u\|_\infty.
                                                                    \tag{6}
$$
Here use (5), $\|D\|\le2$, $\|L\|\le B$ and the geometric series.
Choose the indicated parameters to make the parenthesis at most
$1/100$. Thus $J_C Y$ is an invertible perturbation of $D_C$, with
inverse norm at most $4/(1-4/100)<5$. For $u=(J_C Y)^{-1}1$ we get
$\|u-D_C^{-1}1\|_\infty\le4\cdot5/100$, so $u\ge0$.

Now $a=1-Yu$ vanishes on $C$. Off $C$, $D\tilde u\le0$ since only
the subtracted even average contributes. Thus $a\ge1-5/100$ there,
and $\mathcal P a=\mathcal P1$. This proves the claim.

The shift average only has to approximate zero extension. Projecting
away the even average leaves the contact restriction invertible even
at intersections of several contact hyperplanes. The single $R_T$
survives because it commutes with the three fixed projections.
