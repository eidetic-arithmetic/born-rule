# A gate for the zeros of a two-sided recurrence

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Spectral theorem](hyperplane-spectrum.md#the-spectral-test) · [Exact matrices on nine counters](check_integer_orbits.py) · [Effective zero sets](../../../ops/repo-map-2026-12/literature-and-priority/dossiers/skolem-decision.md#the-first-week-of-statements-and-the-first-proof-records)

## The line test is decidable

In the [moving hyperplane theorem](hyperplane-spectrum.md#the-spectral-test)
one may take arbitrary extra rank-one maps. **The decision between no
laws and multiple laws is effective, uniformly in the dimension.**

Use the effective Skolem zero-set theorem of Alpöge, Anonymous and
Claude ([integer recurrence and output specification](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/91ea0fd91b5fa65ae27c3b5a743ea0b3a856fb14/statements/SkolemProblem.lean#L17-L37),
[project 03](https://math.mit.edu/~drew/alpoge-anon-claude/release/project-03/index.html)).
For integer coefficients and initial values of an arbitrary linear
recurrence on nonnegative indices it computes its zero set as finitely
many points and arithmetic progressions. Repeated characteristic roots
are allowed.

Write $W=\ker a$ and $L_i=Ku_i$. Apply the theorem to the coordinate
sequences of
$$
                      a U^{\pm k}u_i,\qquad k\ge0
$$
in a rational basis of $K$. Each has the form $vT^k w$ for rational
data. Clear the three denominators separately, multiplying the sequence
by a nonzero constant times a positive integer to the power $k$.
Cayley–Hamilton supplies integer recurrence coefficients and the first
terms are integral. Intersect the finitely many coordinate zero sets,
or take their sum of squares using tensor products. Taking both signs
tests **all** orbit contacts. With the projective period, pencil,
finite-place and spectral tests this proves the assertion.

## The converse reduction with just two mixed maps

Given a rational row $a$, an invertible rational matrix $T$ and a
rational column $u$ of size $s$, one can effectively construct a gate
on $3(s+5)$ counters with exactly two mixed maps such that
$$
     \text{no law exists}\quad\Longleftrightarrow\quad
                       aT^k u=0\text{ for some }k\in\mathbb Z.      \tag{1}
$$
These are six-output paired gates. The return is nonsingular hyperbolic.
For integral unimodular $T$ it too is a lattice automorphism. In the
other case of (1), multiple laws exist. This realizes a two-sided
zero test even when no finite place works and all infinite-place
spectral radii are strictly separated from one.

First scale $T$ and $u$ to be integral and enlarge $T$ by unipotent
Jordan blocks of sizes three and two with ones above the diagonal.
Extend $a$ by the first coordinate row on the three-block and zero
on the two-block. Extend $u$ by zero on the three-block and the last
coordinate vector on the two-block. Scale the extended row to be a
primitive integer row. Continue to write $a,T,u$ for these data of
size $n=s+5$. The zero set is unchanged even for negative $k$. The
normal rows $aT^k$ span dimension at least three by the three-block,
and the column $u$ has infinite projective orbit by the two-block.
If these two properties hold already, the padding can be omitted.

Put $W=\ker a$. Choose an integer $v$ with $av=1$ and $Tv$ not a
multiple of $v$. Indeed the integral points of $av=1$ are Zariski
dense in that affine hyperplane, which cannot lie in the finite union
of eigenspaces of the nonscalar $T$. Set $\Pi=I-va$. Choose a rational
basis $v_1,\ldots,v_{n-1}$ of $W$ such that
$$
         aTv_i\ne0\quad(1\le i<n),\qquad
         \Pi Tv=\sum_{i<n} b_i v_i,\quad b_i\ne0\quad(1\le i<n).
$$
Both are nonempty open conditions on bases in the Zariski topology
since $aT|_W\ne0$ and $\Pi Tv\ne0$. Enumeration finds such a choice.
For $P=(v_1,\ldots,v_{n-1},v)$ let
$$
       D_0=\Pi+dP\operatorname{diag}(0,1,\ldots,n-2,0)P^{-1}
$$
with $d$ a positive common denominator making $D_0$ integral. It has
image $W$ and its distinct nonzero eigenvalues include one.

Use the [cubic unit](rank-one-lines.md#a-six-counter-law-missed-by-every-conserved-form)
$\alpha>1$ satisfying $\alpha^3-2\alpha^2+\alpha-1=0$, with complex
conjugate pair of modulus $\alpha^{-1/2}$. On $\mathbb Z[\alpha]^n$
take
$$
              U=\alpha^N T,\qquad D=\alpha^m D_0,\qquad
              E=\alpha^m u e_1^T .
$$
Choose $N>0$ so that at the real place $\|U^{-1}\|<1/2$ and at the
complex place $\|U\|<1/2$. Choose $m>0$ making $\|D\|,\|E\|<1/4$
at the complex place. The spectral radius of the form operator there
is below one by the sum of the squared bounds with multiplicities.
At the real place it is above one since the pure return alone expands.
No finite place passes since $D$ has eigenvalue $\alpha^m$, a unit.
The determinant of the return on the integer lattice is $(\det T)^3$.

In the basis $P$, polynomials over $\mathbb Q$ in $D$ give the field
$K=\mathbb Q(\alpha)$ independently on each of the first $n-1$
diagonal positions and the last rational projector. In fact each
nonzero diagonal entry generates $K$ and their minimal polynomials
are distinct by their unique real roots. The entries of $U$ linking
each such position to the last are nonzero in both directions by
the basis conditions. Multiplication by the diagonal fields thus
gives all matrix units with arbitrary $K$ coefficients. This checks
the **rational** algebra hypothesis.

The pencil test fails and the only extra line has infinite orbit.
It avoids $W$ exactly when the right-hand side of (1) fails. The
spectral test proves (1).

## One negative time changes the answer

For $h\ge1$ and $\delta=0,1$ take
$$
 T=\begin{pmatrix}1&1&0\\0&1&1\\0&0&1\end{pmatrix},\quad
 D_0=\begin{pmatrix}0&0&0\\-2&2&-1\\1&-1&2\end{pmatrix},\quad
 u=(h^2+\delta,2h+1,2)^T,\qquad a=e_1^T .
$$
Use the preceding formulas with $N=8$ and take $m$ large enough that
$$
        5(3/5)^8+2(3/5)^m\big(\|D_0\|_F^2+\|u\|^2\big)<1 .
$$
The eigenbasis of $D_0$ has columns $(0,1,1)^T,(0,1,-1)^T,(1,1,0)^T$
with eigenvalues $1,3,0$ and both required links for each of the first
two columns. The normals span three dimensions and the line orbit
is infinite. Now
$$
                      aT^k u=(k+h)^2+\delta.
$$
For $\delta=0$ there is no law, owing to a single hit at $-h$.
For $\delta=1$ there are multiple laws. The [integer checks](check_integer_orbits.py)
construct the nine-counter matrices, check the spectral bounds and
certify rational algebra dimension 27 by a rank lower bound modulo
101 for $h=1,1000,10^6$.

## Contact equations when the intersection dimension changes

The same theorem makes the following more general test finite. Let
$X,Y$ be subspaces over a number field, $U$ invertible over that field,
and $B_X,B_Y$ unknown symmetric or Hermitian forms at an embedding.
Compute finitely many linear equations equivalent to
$$
       B_X(x)=B_Y(U^k x)\quad
                    (k\ge0,\ x\in X,\ U^k x\in Y).                \tag{2}
$$
Use basis matrices $P_X,P_Y$ and take the kernel of
$[U^kP_X,-P_Y]$. Its two coordinate blocks specify the pair to test.
Each minor is a polynomial in the entries of $U^k$, hence a matrix
coefficient of powers of a finite direct sum of tensor powers, using
a trivial summand for constants. Take rational coordinates and apply
the effective zero-set theorem as above. Boolean combinations of
these ultimately periodic sets give a finite partition into singletons
and arithmetic progressions, each with fixed rank and fixed pivot
minor. The zero matrix uses the empty pivot.

On such a part take kernel basis vectors by Cramer's rule multiplied
by the pivot minor. All their coordinates are polynomials in $U^k$.
Equate the two form pairings on every pair of these vectors. The
coefficients of the unknowns are now polynomials in $U^k,\bar U^k$.
Along $k=k_0+bt$ they are matrix coefficients of powers of one fixed
matrix, using tensor products and taking the $b$th power. Test as many
successive $t$ starting at zero as the dimension of that matrix.
Cayley–Hamilton proves the rest simultaneously for all choices of
forms. The unknown coefficients have never entered a Skolem instance.
Testing both orders of $X,Y$ handles all integer times.
