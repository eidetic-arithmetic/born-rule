# A ten-output gate forcing the Born law

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Hyperbolic return theorem](2026-12-26-hyperbolic.md#decision-and-arithmetic-criterion) · [Exact checker](check_hyperbolic_small.py) · [Two-component line coverage](hyperbolic-examples.md#the-local-directions-at-two)

Four mixed maps and a pure return on six integer counters force a unique Born law on actual lists. Every mixed map has even determinant and the return is unimodular. Each mixed map has a bad local direction, but the return rotates the three residue lines at the prime where the main mixed map becomes singular. The pure return does not commute with that mixed map.

## The four mixed maps

Let $\alpha>1$ be the real root of $X^3-2X^2-1$, put $\beta=\alpha^{-1}$, and use the order $\mathcal O=\mathbb Z[\alpha]=\mathbb Z[\beta]$. The cubic is irreducible by the rational root test and has one real root, since it is negative at both critical points. Its two nonreal conjugates have squared modulus $\beta$ because $N(\alpha)=1$. Use either nonreal embedding $\tau$ of $K=\mathbb Q(\alpha)$ and the lattice $\Lambda=\mathcal O^2$. Define
$$
 W=\begin{pmatrix}0&-1\\1&-1\end{pmatrix},\qquad
 M=\begin{pmatrix}2&-1\\-1&2\end{pmatrix},\qquad U=\alpha^9W.
$$
We have $W^3=I$, $W^{\mathsf T}MW=M$, and $U^3=\alpha^{27}I$. The eigenvalues of $U$ have moduli $\alpha^9$ at the real place and $\beta^{9/2}$ at the two other embeddings. In particular the return is hyperbolic.

Put
$$
 r=1-\beta-\beta^2,\qquad
 F=\begin{pmatrix}1&-1\\1&-3\end{pmatrix},\qquad
 B=\begin{pmatrix}1&1-r\\r&1-3r\end{pmatrix},\qquad
 f=88+18\beta+40\beta^2.
$$
The mixed maps are
$$
         D_j=\alpha^7 B W^j\quad (j=0,1,2),\qquad D_*=fI.       \tag{1}
$$
The gate outputs $D(x+y),D(x-y)$ for the four mixed maps, together with $Ux,Uy$. All act by integer matrices in the two power bases of $\mathcal O$. The identity $\beta^3+2\beta=1$ gives $\det_K B=\beta^2-\beta$, of norm $-2$, and $N(f)=8$. Thus the three $D_j$ have absolute integral determinant $2$, and $D_*$ has absolute integral determinant $64$. The return has absolute integral determinant one. In particular no word containing a mixed map has the determinant of a power of the return.

## The conserved form

For $c\in K$, write $\nu(c)=|\tau c|^2$. The two columns of $B$ are $u=(1,r)^{\mathsf T}$ and $Fu$. Since $MF$ is symmetric, the Hermitian matrix $Q=(\tau B)^* M\tau B$ has real entries. For a real symmetric matrix $Q$, direct multiplication gives
$$
    \sum_{j=0}^2 (W^j)^{\mathsf T}QW^j=(Q_{11}+Q_{22}+Q_{12})M.
$$
The scalar on the right is $(\tau u)^*(M+F^{\mathsf T}MF+MF)\tau u$. The matrix in parentheses is $\bigl(\begin{smallmatrix}5&-4\\-4&11\end{smallmatrix}\bigr)$. Here
$$
 \nu(r)=10+2\beta+4\beta^2,\qquad \tau r+\overline{\tau r}=6+\beta+\beta^2,
 \qquad \nu(f)=-8+16\beta+4\beta^2.
$$
These identities follow by multiplication in the power basis, using $c\nu(c)=N(c)$ in the real embedding. The three $D_j$ contribute $\beta^7(91+18\beta+40\beta^2)M$ to the sum of their Gram matrices. The exact scalar identity
$$
 \beta^9+2\beta^7(91+18\beta+40\beta^2)+2(-8+16\beta+4\beta^2)=1       \tag{2}
$$
holds modulo $\beta^3+2\beta-1$. It proves conservation of $H(x)=(\tau x)^*M\tau x$ in the form $H=H\circ U+2\sum_D H\circ D$. The parallelogram identity gives conservation for the full gate. Normalized readings of $H$ give a list law.

## The integral algebra at two

Set $A=\mathbb Z[U,D_0,D_1,D_2,D_*]$. Over $\mathbb Z_2$ the order is a product $R_1\times R_2$ of unramified discrete valuation rings with uniformizer two, since $X^3-2X^2-1$ factors modulo two as $(X-1)(X^2+X+1)$. The residue fields are $\mathbb F_2$ and $\mathbb F_4$. In the latter let $\gamma$ be the residue of $\alpha$. The reduction of $U$ is $(W,W)$ and the reduction $d$ of $D_0$ is
$$
              d=\left( L,\ \gamma(I+E_{12})\right),
              \qquad L=\begin{pmatrix}1&0\\1&0\end{pmatrix}.       \tag{3}
$$
In particular $U$ and $D_0$ do not commute, as is already seen in the first factor. The two mixed maps $D_0,D_1$ do not commute there either: $L^2W=LW$ while $LWL=L$.

The reduced algebra contains the separate identities of the two factors. Indeed $(d^2+d)^2=(0,I)$, using $L^2=L$ and $\gamma^2+\gamma=1$. Multiplying this projection by $d^2$ gives $(0,\gamma^2 I)$, so it supplies the full scalar field in the second factor. In particular the second factor contains $(0,E_{12})$ by (3). Multiplying by $W$ on the left gives $E_{22}$, and on the right gives $E_{11}+E_{12}$. Then $W E_{11}=E_{21}$ gives the remaining matrix unit. In the first factor $WL=E_{11}$, and multiplication by $W$ and addition again give all matrix units. This proves surjectivity onto $M_2(\mathcal O/2\mathcal O)$. The quotient of $M_2(\mathcal O_2)$ by $A_2$ is a finitely generated $\mathbb Z_2$-module equal to twice itself, so it is zero by Nakayama's lemma. Consequently $A_2=M_2(\mathcal O_2)$ and $\mathbb Q A=M_2(K)$ by rank.

## One ray and no simultaneous bad direction

There is only one nonzero invariant rational space, $K^2$. Let $H'$ be a positive semidefinite conserved form there. On the real-place summand $H'(v)\ge H'(U^3v)=\alpha^{54}H'(v)$, so positivity puts that summand in the kernel. On the remaining complex summand use the Euclidean norm for the metric $M$. For the largest eigenvalue $t$ of $H'$ in this metric, $tH-H'$ is a conserved positive semidefinite form. Its kernel is a nonzero space invariant under the return and mixed maps. It is complex-linear because $U^3$ acts by the nonreal scalar $\tau(\alpha^{27})$. To see that this scalar is nonreal, $\alpha^{27}$ generates the cubic field since its real value exceeds one and its other conjugates have modulus less than one. The rational algebra contains every matrix unit, so the kernel of $tH-H'$ is the entire complex summand. Thus $H'$ is a multiple of $H$.

For the local test the only candidate prime is two, and $T=U^3$ is a scalar unit there. In either factor of $\mathcal O_2$, write a nonzero component of a vector as $2^m v$ with $v$ primitive. Its orbit under $M_2(R_i)$ is $2^m R_i^2$. The norm-two determinant of $D_0$ has valuation one in $R_1$ and valuation zero in $R_2$. Thus in the second component $D_0$ has full integral image. In the first its image contains $2R_1^2$ by the adjugate identity and reduces to the line through $(1,1)^{\mathsf T}$. The three maps $U^aD_0$ for $a=0,1,2$ cover all three lines in the first residue field, because $W$ cycles them, and still have full image in the second component. For every local vector $x$, pick the map $G=U^aD_0$ matching its primitive residue line in the first factor, with arbitrary choice for a zero component. Then $G^{-1}x\in A_2x$, which gives $T^{b_G}G^{-1}x\in A_2x$.

For every individual $U^a D_j$, a primitive residue in the first factor outside the corresponding line witnesses failure. The scalar $f$ is divisible by two in both factors, so every $U^aD_*$ also has a bad direction. Thus the one possible prime assignment has no common witness, even though each of its single-map tests can fail. The hyperbolic return theorem forces the unique law
$$
     \Pr(x\mid L)=\frac{H(x)}{\sum_{y\in L}H(y)},\qquad
     H(x)=\tfrac12|\tau(x_1+x_2)|^2+\tfrac32|\tau(x_1-x_2)|^2.
$$
The two terms are squared moduli in orthonormal coordinates for $M$. Six is the smallest number of integer counters for noncommuting maps on a free module over a cubic order, since all order-linear maps in module rank one commute.

## The same mixed maps with a common bad direction

Replace only the pure return by $U'=\alpha^9 I$. The Gram identity (2) is unchanged. The rational algebra is still $M_2(K)$, since $W=D_0^{-1}D_1$ belongs to it by Cayley–Hamilton and hence so does the original return $\alpha^9W$. The argument for the single conserved ray applies with the new scalar return.

At the linear residue factor $U'$ acts as the identity. Each $D_j$ now has the same diagonal residue image, the line through $(1,1)^{\mathsf T}$, because the right factors $W^j$ preserve the domain. The last mixed map vanishes on that residue factor. Thus assigning two to every mixed map has common bad vector $e_1=(1,0)^{\mathsf T}$: the reduction of $(U')^{b_G}e_1$ is outside every mixed image. For an explicit second law, select labels whose residue is outside the diagonal line. The pure outputs preserve selection and every mixed output is unselected. Read only the selected occurrences when there are any, with equal probabilities on those occurrences, and use the Born rule on lists with none. This preserves the operated total and outside probabilities. On $(e_1,e_1+e_2)$ it gives $(1,0)$ while the Born rule gives $(1/2,1/2)$.
