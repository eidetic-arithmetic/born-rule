# A constituent exchange in the first composite BFSS collision

The low-energy $1+2$ collision has a contribution in which a different constituent emerges as the singleton. We evaluate it by a distribution supported on one pair diagonal in the **free** three-particle space. It is essential to retain the normalization of the bound state, the three labelings, the spin rotation between their Jacobi frames and the part of the stationary formula quadratic in the source.

## 1. The term to evaluate

Use the common free three-constituent space and maps
$$
 U_i f=\Gamma_1^* f(c_i)\ \widehat\otimes\ \tau(y_i),\qquad
 \tau(y)=a|y|^{-9}Y(\widehat y),\quad |a|^2=1890\sqrt2,\quad
 g_i=[B_0,\chi_i]U_i,\quad \mathcal G=3^{-1/2}\sum_{i=1}^3 g_i
$$
of [the three-color source calculation](BFSS-Three-Color-Source.md#3-three-free-constituents-and-the-source-on-a-labeled-pair). The angular singlet $Y$ has unit norm with ordinary area on $S^8$, and $a$ is from [the absolute tail theorem](BFSS-Bound-State-Tail.md#theorem-1-absolute-tail-and-sharp-moment). The free charge $B_0$ has square $h_0=-\tfrac12(\Delta_{c_i}+\Delta_{y_i})$. Use $d$, the angular charge at momentum length one, with $d^2=1/2$. For the direct edge and the propagation pairing use [equations (1), (9)–(11)](BFSS-Three-Color-Source.md#6-separating-the-direct-terms). Their combined contribution to $k^{-9}(S_{12}(k)-1)$ on ordinary degrees at least three is
$$
\mathcal X=-2\pi i\big(\{d,F^{\rm edge}\}-\mathcal L_{B_0}(\mathcal G)\big).
\tag{1}
$$

### Theorem 1. Exchange residue and absence of a self term

On this compression, (1) equals the compression of the smooth angular kernel
$$
\boxed{\displaystyle
\frac{2\pi i}{3}\sum_{i\ne j}
                  \big(h_{y_i} U_i\big)^* U_j,\qquad
 h_y=-\tfrac12\Delta_y .}
\tag{2}
$$
Here $h_y$ acts just on the $\tau$ factor, using the traceless distribution specified in Section 3. Set $x=n'\cdot n$, $D(x)=5+4x$. The ordinary and parity-weighted normalized spin traces of the kernel in (2) are
$$
\boxed{\displaystyle
 X_0(x)=\frac{i\sqrt6}{589824\pi^4}\frac1{D(x)}+p_1(x),
 \qquad X_\Pi(x)=3^8 X_0(x),}
\tag{3}
$$
where $p_1$ is a polynomial of degree at most one. The residue convention is the coefficient of $1/(5+4x)$. The pole is outside the physical angular interval. No local exterior interaction coefficient has been used to determine it.

## 2. Removing the cutoff and the diagonal terms

Put $W_i=(\chi_i-1)U_i$. On angular waves of degree at least two,
$$
W_i f\in D(B_0),\qquad g_i f=B_0 W_i f-W_i d f .
\tag{4}
$$
For the domain check, on $|c_i|\asymp r$ the tail has $y_i$-norm on $|y_i|\gtrsim r$ of order $r^{-9/2}$. At small $r$ the $c_i$ wave vanishes to at least order two, so the product has shell norm $O(r^2)$ and first derivatives $O(r)$. At large $r$ use [the spherical estimate (3)](BFSS-On-Shell.md#2-bounds-on-spherical-waves-and-the-source), giving $O(r^{-4})$ for the product and its derivatives. The factor $W_i d f$ is in $L^2$ already for $f$ of degrees at least two. Near the pair diagonal away from the origin $W_i$ vanishes. Thus (4) follows by the free charge equation for $\tau$ off zero proved in [the source calculation](BFSS-Three-Color-Source.md#3-three-free-constituents-and-the-source-on-a-labeled-pair), with no boundary term.

Use $\mathcal L_{B_0}(g_i,g_j)$ to denote the left-right version of the four terms in [equation (1) there](BFSS-Three-Color-Source.md#1-the-stationary-formula-in-charge-variables). On inputs of degrees at least three, substitution of (4) on the left gives
$$
\mathcal L_{B_0}(g_i,g_j)=\{d,W_i^*g_j\}.
\tag{5}
$$
In fact, before taking the limit, the two groups of terms at $R_\epsilon=(B_0^2-1/2-i\epsilon)^{-1}$ combine to $\{d,W_i^*(B_0^2-1/2)R_\epsilon g_j\}$ by $d^2=1/2$. This uses (4) also on $d f$ whose degrees are at least two. The middle multiplier tends strongly to identity since the free Hamiltonian has no eigenvalue at $1/2$. All pairings on the left have the boundary values in the source proof.

Write $F^{\rm edge}$ as the average of the three identical labeled expressions $(\chi_i U_i)^*g_i$. For $i=j$ the remaining pairing before the factor $-2\pi i$ is $\{d,U_i^* g_i\}$. It is zero. Indeed the internal derivative in $[B_0,\chi_i]$ has zero expectation in the even tail, and the center derivative gives
$$
U_i^*g_i=\Gamma_1 [D_{c_i},m(c_i)]\Gamma_1^*,\qquad
m(c_i)=\int (\chi_i-1)|\tau(y_i)|^2\,dy_i .
$$
The multiplier $m$ is homogeneous of degree $-9$, with an absolutely convergent integral for nonzero $c_i$. The anticommutator is the shell pairing of $[h_{c_i},m]$, zero at equal energies. One can insert inner and outer radial cutoffs when moving the derivatives. The two waves vanish to order at least three, giving an inner boundary error $O(r^4)$; at infinity the annular spherical estimate gives decay. For $i\ne j$ the support of $g_j$ misses that of $\chi_i$, so $-W_i^*g_j=U_i^*g_j$. Thus (1) reduces to $-2\pi i/3$ times the sum of the off-diagonal anticommutators.

## 3. Moving the free equation to a pair diagonal

Identify the slow 44 with complex traceless symmetric matrices with their Euclidean tensor norm. Choose the phase of the singlet so that
$$
Y(\widehat y)=\left(\frac9{8\Omega}\right)^{1/2}
          (\widehat y\otimes\widehat y-1_9/9),
\qquad \Omega=|S^8|=\frac{32\pi^4}{105}.
$$
Use the distribution
$$
\tau(y)=\frac{a}{63}\left(\frac9{8\Omega}\right)^{1/2}
                      (\partial_y\partial_y)_0 |y|^{-7},
\qquad
h_y\tau(y)=\frac{a\Omega}{18}\left(\frac9{8\Omega}\right)^{1/2}
                      (\partial_y\partial_y)_0\delta_0 .
\tag{6}
$$
The subscript zero denotes the traceless Hessian. The first expression agrees with the ordinary tail off zero, and the second uses $-\Delta |y|^{-7}=7\Omega\delta_0$. Tracelessness removes the scalar contact in the first distribution. Equivalently it is the principal value of the degree $-9$ function with zero angular mean.

For $i\ne j$ we have
$$
\begin{split}
\{d,U_i^*g_j\}
 &=U_i^*(B_0 g_j+g_j d)\\
 &=U_i^*(h_0-1/2)W_j\\
 &=\big((h_0-1/2)U_i\big)^*W_j
   =-(h_{y_i}U_i)^*U_j .
\end{split}
\tag{7}
$$
The first equality transfers a charge using $B_0 U_i=U_i d$ off $y_i=0$. The second uses (4). In the third, $(h_0-1/2)U_i$ is supported at $y_i=0$ by (6) and the free $c_i$ equation. Near that diagonal away from the triple origin, $W_j=-U_j$.

For precision, work first with smooth angular data of degrees at least three. Restrict the integrations by parts by smooth cutoffs in the total Jacobi radius $r=(|c_i|^2+|y_i|^2)^{1/2}$. In the first line of (7), on the transition of $\chi_j$ all $|c_j|,|y_j|,|c_i|,|y_i|$ are comparable to $r$ by the fixed small ratio. In the third line $W_j$ is supported where $|y_j|\gtrsim r$. On $r\asymp R\ll1$ the two factors $U_i,W_j$ after rescaling are $O(R^{3-9})$ each, with the first interpreted using (6) as a bounded distribution on the fixed annulus. Differentiation costs $O(R^{-1})$. Thus second-order cutoff errors are $O(R^{18+2(3-9)-2})=O(R^4)$, and charge boundary terms obey the same vanishing bound. On large annuli off the $i$ diagonal the two factors and their first derivatives are bounded by $C R^{-9}$, enough with a derivative of the cutoff. Near the $i$ diagonal the two center lengths are comparable to $R$, including $|c_j|$ since the two axes have nonzero cosine. Smooth angular extensions with any fixed number of position derivatives cost $O(R^{-4})$ there by sphere stationary phase (or by the nondegenerate critical points at the two poles and integration by parts elsewhere). In scaled variables the principal value in (6) costs at most one derivative of the test by subtraction of its value at $y_i=0$, losing at most one additional factor $R$ on the waves. These estimates again give vanishing boundary terms. The same bounds with two derivatives handle the contact on the last line. This proves (7), and then (2). The Fourier evaluation next gives a bounded smooth kernel, so the identities extend on the stated compression by density.

## 4. Kinematics and the spin contraction

For each ordered pair of axes write
$$
\begin{pmatrix}c_j\\y_j\end{pmatrix}
=\begin{pmatrix}u&v\\-v&u\end{pmatrix}
 \begin{pmatrix}c_i\\y_i\end{pmatrix},
\qquad u=-1/2,\qquad v=\pm\sqrt3/2 .
$$
In the momentum integral of (2) fixing $p_{c_i}=n'$, $p_{c_j}=n$ gives
$$
q_i=p_{y_i}=\frac{n-u n'}v,\qquad
q_j=p_{y_j}=\frac{u n-n'}v,\qquad
Q=|q_i|^2=|q_j|^2=\frac{5+4x}{3},\quad
H=q_i\cdot q_j=\frac{-4-5x}{3}.
\tag{8}
$$
The absolute Jacobian in this integral is $|v|^{-9}$. The nonunitary Fourier transform of (6) is $-a\Omega Y(\widehat q)/9$ for $\tau$ and $-a\Omega |q|^2 Y(\widehat q)/18$ for $h_y\tau$. For a single summand of (2), excluding the prefactor, the resulting matrix is therefore
$$
\frac{|a|^2\Omega^2}{162(2\pi)^9 |v|^9}\,
 Q\,\left(1\otimes Y(\widehat q_i)\right)^*
             \mathcal O_{ij}\left(1\otimes Y(\widehat q_j)\right),
\tag{9}
$$
where $1\otimes Y$ inserts the indicated internal vector, and $\mathcal O_{ij}$ is the unitary spin frame change from $j$ to $i$. The factor $(2\pi)^{-9}$ comes from the two external spherical extensions. One may also obtain (9) by transforming the position variables to $(y_i,y_j)$, an invertible linear map with the same inverse Jacobian. In these two variables the distributions in (6) are a tensor product. Cutting off at large total radius convolves their transform with a Schwartz approximate identity, converging uniformly at the frequencies (8) since both are bounded away from zero. At the triple origin the product against the angular extensions is independent of deleting a small ball, by the $O(R^4)$ estimate with the two derivatives in (6).

Take normalized trace over the external $\mathcal S$. In the common exterior polarization each of eight complex modes has two color copies. The change $\mathcal O_{ij}$ acts by the exterior power of the two by two color rotation, with no vacuum phase. On the four occupations $00,10,01,11$ of a single mode its diagonal entries are $1,u,u,1$. Tracing over the first copy gives $(1+u)$ times identity on the second. With the first parity inserted, the result is $(1-u)$ times the second parity. To check the product over eight modes, an off-diagonal matrix element in the second occupations after tracing the first vanishes by conservation of the total occupation of each mode. On diagonal entries, signs for rearranging graded factors cancel. After division by 256 the two factors are consequently
$$
\left(\frac{1+u}{2}\right)^8=4^{-8},
\qquad \left(\frac{1-u}{2}\right)^8=(3/4)^8
$$
on the even internal vectors. The remaining contraction is
$$
Q\,\langle Y(\widehat q_i),Y(\widehat q_j)\rangle
      =\frac{9H^2/Q-Q}{8\Omega}.
\tag{10}
$$
At the zero $x=-5/4$ of $D(x)$ one has $H=3/4$. Thus the coefficient of $1/D(x)$ in (10) is $243/(128\Omega)$ and the remainder is linear. The six ordered label choices give identical traces. The ordinary trace coefficient of (2) is
$$
4\pi i\,\frac{|a|^2\Omega^2}{162(2\pi)^9 |v|^9}
               \,4^{-8}\frac{243}{128\Omega}
  =\frac{i\sqrt6}{589824\pi^4}.
$$
The parity trace coefficient, and the entire traced kernel, are larger by $3^8$. This proves (3). $\square$

[Checks](checks/check_bfss_constituent_exchange.py) test the resolvent cancellation, the Jacobi constraints, the partial traces and the residue. The second pole lies off the real sphere because the two particles carry **unequal** longitudinal momenta. This calculation fixes a pole of the continued rational coefficient. It does not isolate an independent observable probability for a labeled history.
