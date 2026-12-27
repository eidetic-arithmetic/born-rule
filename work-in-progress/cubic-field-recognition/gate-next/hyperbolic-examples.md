# A Born law with no individually sufficient mixed map

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Hyperbolic return theorem](2026-12-26-hyperbolic.md#decision-and-arithmetic-criterion) · [Exact checker](check_hyperbolic_examples.py)

There is a paired gate on six integer counters whose unique list law is the complex two-coordinate Born rule. The pure return and mixed maps do not all commute. The determinant of every mixed map is a power of two in absolute value and the return is unimodular. Every mixed map fails the local copying test on some label. At the common prime two no label fails the test for all maps at once.

## The gate

Let $k=1024$, and let $\alpha>1$ be the real root of $X^3-2kX^2-1$. This cubic is irreducible by the rational root test and has one real root, since the values at its critical points $0$ and $4k/3$ are both negative. Put $K=\mathbb Q(\alpha)$ and $\mathcal O=\mathbb Z[\alpha]$. Use the positive number $\beta=\alpha^{-1}$ and either nonreal embedding $\tau$. The norm of $\alpha$ is one, so
$$
 |\tau\alpha|^2=\beta,\qquad \beta^3+2k\beta=1.
$$
The lattice is $\Lambda=\mathcal O^2$. All the following $2$ by $2$ matrices act as integer matrices on the basis $(1,\alpha,\alpha^2)$ of each coordinate. For $x,y\in\Lambda$ the gate has mixed outputs $D(x+y),D(x-y)$ for each indexed $D\in\mathcal P$, and pure outputs $Ux,Uy$. Define
$$
 R=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\qquad
 S=\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad U=\alpha^6R.
$$
Then $T=U^2=\alpha^{12}I$ is central. The return has expanding eigenvalues at the real embedding and contracting ones at the nonreal embeddings.

Write $E_{ij}$ for the matrix units. The first 256 indexed members of $\mathcal P$ are
$$
 D(a,b,J)=\alpha (I+aE_{12})(I+bE_{21})
                 \begin{pmatrix}1&0\\0&2\end{pmatrix}J,
 \qquad a,b\in C,\quad J\in\{I,R,S,RS\},                       \tag{1}
$$
where
$$
 C=\{0,-1,-\alpha,-\alpha^2,1-\alpha,\alpha-\alpha^2,
                \alpha^2-1,1+\alpha+\alpha^2\}.
$$
The remaining members of $\mathcal P$ are $2^\ell\alpha^j I$, with multiplicity $m_{j,\ell}$ in the table. These are the base-four digits of $65120,65120,992$ in rows $2,3,4$ respectively.

| $j\backslash\ell$ | 2 | 3 | 4 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 1 | 2 | 3 | 3 | 3 |
| 3 | 2 | 1 | 2 | 3 | 3 | 3 |
| 4 | 2 | 3 | 3 | 0 | 0 | 0 |

For example $D(0,0,I)$ does not commute with $D(0,0,S)$, and the latter does not commute with $U$. Every matrix in (1) has determinant $\pm 2\alpha^2$ over $K$, so its determinant on $\Lambda$ is $\pm8$. The scalar matrices in the table have determinant $2^{6\ell}$ on $\Lambda$, and $|\det U|=1$.

## Conservation and the single quadratic ray

For $c\in K$ let $\nu(c)=|\tau c|^2$. The coefficient vectors of $C$ in the power basis have sum zero and Gram matrix $4I$. Consequently
$$
 \sum_{c\in C} \nu(c)=F=4(1+\beta+\beta^2),\qquad \sum_{c\in C}\tau c=0.
$$
The matrix before $J$ in (1), divided by $\alpha$, has entries $1+ab,2a,b,2$. For any complex matrix $B$, summing $(BJ)^*(BJ)$ over these four $J$ gives $2\operatorname{Tr}(B^*B)I$ by sign cancellation and interchange of the coordinates. The contribution of (1) to $\sum_D (\tau D)^*(\tau D)$ is therefore
$$
 2\beta(320+40F+F^2)I
  =(992\beta+384\beta^2+416\beta^3+64\beta^4+32\beta^5)I.        \tag{2}
$$
In fact the constant terms from $\nu(1+ab)$ and $4$ sum to $5\cdot 8^2$, the cross terms in $\nu(1+ab)$ sum to zero, and the separate $4\nu(a)$ and $\nu(b)$ terms sum to $5\cdot 8 F$.

Using $\beta^3+2048\beta=1$ gives the identity
$$
 \frac{1-\beta^6}{2}
   =992\beta+65504\beta^2+65536\beta^3+1056\beta^4+32\beta^5.      \tag{3}
$$
For instance start with $\beta^3+2048\beta$, replace the pure term $\beta^3$ by $\beta^6+2048\beta^4$, replace $64$ of the $\beta$ terms using $\beta=\beta^4+2048\beta^2$, then replace $64$ of the resulting $\beta^2$ terms using $\beta^2=\beta^5+2048\beta^3$. The difference between (3) and (2) is supplied by the table. As $(\tau U)^*(\tau U)=\beta^6 I$, the form $H(x)=\|\tau x\|^2$ satisfies
$$
 H(x)=H(Ux)+2\sum_{D\in\mathcal P}H(Dx).                        \tag{4}
$$
This form is positive on each nonzero label. Its normalization is a law by the parallelogram identity.

In fact $A=\mathbb Z[U,\mathcal P]=M_2(\mathcal O)$. Let $M_i=D(0,-i,I)$ for $i=0,1$ and let $M_i'=M_iS$, another letter in (1). The differences $M_0-M_1$ and $M'_0-M'_1$ are $\alpha E_{21}$ and $\alpha E_{22}$. Subtracting twice these matrices from $M_0'$ and $M_0$ respectively gives $\alpha E_{12}$ and $\alpha E_{11}$. Thus $A$ contains $\alpha I$ together with its integral inverse $(\alpha^2-2k\alpha)I$, and all four matrix units. In particular $K^2$ is the only nonzero invariant rational space.

Let $Q$ be a real positive semidefinite form satisfying (4). On the real-place summand of $K^2\otimes_{\mathbb Q}\mathbb R$, iteration gives $Q(v)\ge Q(U^2v)=\alpha^{24}Q(v)$. That summand lies in the kernel, and positivity removes its cross terms. On the complex-place summand let $\lambda$ be the largest eigenvalue of the real symmetric matrix of $Q$ in the Euclidean metric. The top eigenspace consists of the vectors where $Q(v)=\lambda H(v)$. Equations (4) for the two forms show that this space is invariant under $U$ and every $D$: all terms in the sum for $\lambda H-Q$ are nonnegative, so each vanishes at a top eigenvector. The space is complex-linear since $U^2$ acts there as the nonreal scalar $\tau(\alpha^{12})$. This scalar is nonreal because $\alpha^{12}$ generates the cubic field, having real value greater than one and conjugates of modulus less than one. The top eigenspace is invariant under the complex matrix units by the calculation of $A$. It is therefore the entire complex summand. This proves the first test of the hyperbolic theorem.

## The local directions at two

The only candidate prime in the second test is $2$. As $X^3-2kX^2-1$ reduces to $(X-1)(X^2+X+1)$, Hensel lifting gives
$$
  \mathcal O_2=\mathbb Z_2\otimes\mathcal O=R_1\times R_2,
  \qquad R_1/(2)=\mathbb F_2,\quad R_2/(2)=\mathbb F_4,
$$
where both factors are unramified discrete valuation rings with uniformizer $2$. Thus $A_2=M_2(\mathcal O_2)$. On either factor, a nonzero local vector is $2^m v$ with $m\in\mathbb Z$ and $v$ primitive, and its orbit under $M_2(R_i)$ is exactly $2^mR_i^2$. A zero component can be ignored. The factor $T^{b_G}$ in the local test is a scalar unit here.

The mod-$2$ image of (1) on either component is the line spanned by $(1+\bar a\bar b,\bar b)^{\mathsf T}$, regardless of $J$. To select a line of slope $t$, choose $(\bar a,\bar b)=(0,t)$. To select the vertical line, choose $(\bar a,\bar b)=(-1,1)$. These choices can be made independently on both components, since $C$ is a full set of representatives of $\mathcal O/2\mathcal O\simeq\mathbb F_2\times\mathbb F_4$. Every pair of lines therefore occurs. For a matrix of (1), its local integral image contains $2R_i^2$ by the adjugate identity, so a primitive vector belongs to its image exactly when its residue belongs to the indicated line. Choose the pair of lines of the primitive component residues of the input. The corresponding $D$ satisfies $D^{-1}x\in A_2x$ and hence succeeds in the local test on that input.

Every individual $G=D$ or $UD$ has a local bad direction. Its reduction on either factor has rank one for a map in (1) and rank zero for a scalar filler. In fact $U$ reduces to $I$ since $\alpha^3\equiv1\pmod2$. A primitive residue outside the image of $G$ witnesses a failure. But no vector is bad for all $G$, by the pair-of-lines argument. This proves the second test. The hyperbolic theorem now forces the unique law on actual lists:
$$
 \Pr(x\mid B)=\frac{|\tau x_1|^2+|\tau x_2|^2}
                     {\displaystyle\sum_{y\in B}(|\tau y_1|^2+|\tau y_2|^2)}.
$$
Here the sum counts occurrences. Every word containing a mixed operation has even determinant, so no such word can equal a power of the unimodular return. The arithmetic test certifies copying through circuits with additions and subtractions.

## A shared bad direction with the same harmonic ray

Keep the same field, module and return. Replace (1) by four copies each of $\alpha B_0$ and $\alpha B_0 S$, with $B_0=\operatorname{diag}(1,2)$. They contribute $20\beta I$ to the sum in (2). Replace the scalar table by the base-four digits of (3) minus this contribution. In detail, for each $j=1,\ldots,5$, expand the corresponding coefficient of
$$
       972\beta+65504\beta^2+65536\beta^3+1056\beta^4+32\beta^5
$$
in base four. For each digit at $4^\ell$ include that many copies of $2^\ell\alpha^j I$. Every coefficient is divisible by four, so all these matrices vanish modulo two. The two indexed matrix types have horizontal image modulo two.

The conserved quadratic cone is still the single ray $\mathbb R_{\ge0}H$. In the rational algebra $U^2$ generates the scalar field, hence the algebra contains $B_0$ and $B_0 S$. The two diagonal projections are polynomials in $B_0$ and $S=B_0^{-1}(B_0 S)$ belongs as well. These give all the matrix units. The proof of the single ray uses only that fact and (4).

This time the assignment $p(G)=2$ for every $G$ has the common bad vector $e_2=(0,1)^{\mathsf T}$. Indeed every $G$ has even second row and $T\equiv I\pmod2$, so $T^{b_G}e_2$ cannot lie in $G\mathcal O_2^2$. An explicit rival law follows by reading just the occurrences whose second coordinate is nonzero modulo $2\mathcal O$. Give equal mass to those occurrences when there is at least one, and use the Born law on the remaining lists. The mixed outputs never enter the selected set of labels, and the pure outputs preserve membership. Thus the selected count and the selected operated count are conserved. The two laws on $(e_1,e_2)$ give $(1/2,1/2)$ and $(0,1)$.
