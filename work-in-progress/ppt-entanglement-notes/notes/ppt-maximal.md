# How close can a PPT Kraus space come to maximal Schmidt number?

Research manuscript, December 13, 2026. This continues [the dimension-dependent length theorem](ppt-uniform.md). We investigate the Christandl–Müller-Hermes–Wolf conjecture that a PPT state on $\mathbb C^d\otimes\mathbb C^d$ has Schmidt number less than $d$ for $d\ge2$. Theorem 3 in §3 proves the conjecture for every sufficiently large dimension. The proof uses §1 but is independent of the mixed-trace analysis in §2. The [subsequent finite-dimensional proofs](ppt-six.md) settle the conjecture in full.

We use $T$ for the CP map of a state, without trace normalization. Put $D=J(T)^{\Gamma_{\rm in}}$ and let $F$ be the swap on $\mathbb C^d\otimes\mathbb C^d$. Write $\operatorname{Tr}$ for matrix traces, using $\operatorname{Tr}_{\rm op}$ when treating $T$ itself as a $d^2$-dimensional linear operator. Let $n_\pm=d(d\pm1)/2$.

## 1. A spectral constraint and an almost opposite inequality

If the Schmidt number is $d$, there is a choice of Kraus coordinates and an invertible output filter such that the Kraus tuple has the form
$$
               K_0=I,\qquad K_i=A_i\quad(1\le i\le r)
$$
and, for a positive semidefinite matrix $H$ with $\operatorname{Tr} H<1$,
$$
 \operatorname{spr}\left(\sum_{i=1}^r z_i A_i\right)^2\le z^*Hz
                       \qquad(z\in\mathbb C^r).                    \tag{1}
$$
Here $\operatorname{spr}$ denotes spectral radius. To see this use the separating coefficient-space form in Theorem C of the companion proof directly on this tuple before filtering. It has negative trace and is nonnegative on all coefficients producing a singular matrix. There is exactly one negative eigenvalue, since every two-dimensional complex subspace contains a nonzero zero of the homogeneous determinant. Diagonalize by changing Kraus basis and rescale the form to $-|z_0|^2+z^*Hz$. The zeroth Kraus matrix is invertible, so it may be turned into $I$. For any eigenvalue $\lambda$ of the sum in (1), test the singular coefficients $(-\lambda,z)$. This spectral-radius observation is closely related to Lemma 4 of [*A threshold for maximal Schmidt number from spectrum*](https://arxiv.org/abs/2609.34255).

Write
$$
    M_{ij}=\operatorname{Tr}(A_i A_j),\qquad
    a=\sum_i|\operatorname{Tr}A_i|^2,\qquad m=\|M\|_{\rm HS}^2 .
$$
Unitary changes among the $A_i$ are still allowed, transforming $H$ accordingly. By unitary congruence take the complex symmetric $M$ to diagonal form with its singular values $s_1\ge s_2\ge\cdots\ge0$ on the diagonal. By (1),
$$
                 \sum_i s_i \le d\operatorname{Tr}H<d .             \tag{2}
$$

On the other hand put $Q=DF$. This matrix has the same characteristic polynomial as $D^{1/2}F D^{1/2}$, so has real eigenvalues and at most $n_+$ positive ones. Moreover
$$
 Q=\sum_i K_i^*\otimes K_i,\qquad
     \operatorname{Tr}Q=d^2+a,\qquad
     \operatorname{Tr}Q^2=\operatorname{Tr}_{\rm op}T^2
                          =d^2+2a+m ,                               \tag{3}
$$
where $i=0$ is included in the formula for $Q$. By Cauchy–Schwarz on its positive eigenvalues,
$$
              m\ \ge\
       \frac{d-1}{d+1}(d^2+2a)+\frac{a^2}{n_+}.                    \tag{4}
$$
In particular, since $m<d^2$, substitution of $a=d$ on the right shows $a<d$. And $s_1\ge m/\sum s_i$ gives
$$
             s_1>d-2,\quad \sum_{i>1}s_i<2,\quad
             \sum_{i>1} H_{ii}<2/d .                               \tag{5}
$$
The last inequality uses $s_1\le d H_{11}$. Thus in this normalization one additional Kraus direction $B=A_1$ consumes almost all the spectral budget. Every eigenvalue $\lambda_j$ of $B$ lies in the unit disk, and
$$
       \sum_j(1-\operatorname{Re}\lambda_j^2)<2 .
$$
In particular $\sum_j |1-\lambda_j^2|^2<4$, by $|1-z|^2\le2(1-\operatorname{Re}z)$ on that disk. Also $|\operatorname{Tr} B|<\sqrt d$.

List the eigenvalues of $Q$ in two groups, $n_+$ nonnegative and $n_-$ nonpositive, padding with zeros in either group. Then
$$
     \sum_{+}(\lambda-2)^2+\sum_{-}(\lambda^2+4|\lambda|)
        =\operatorname{Tr}Q^2-4\operatorname{Tr}Q+4n_+
        <2d-2a .                                                     \tag{6}
$$
Consequently the positive group is concentrated near two, with fewer than $2d$ entries below one.

## 2. Mixed triangles and the exceptional directions

A stronger consequence involves ordinary mixed traces without symmetrizing. Put $E=T-\mathrm{id}$, a CP map with Kraus matrices $A_i$.

**Proposition 1.** Under the maximal-Schmidt-number hypothesis in this normalization,
$$
  \operatorname{Tr}_{\rm op}E^3
       = \sum_{i,j,k\ge1} |\operatorname{Tr}(A_i A_j A_k)|^2
       =O(d^{3/2}),\qquad
  \operatorname{Tr}_{\rm op}T^3=4d^2+O(d^{3/2}) .
$$

**Proof.** Let $S$ be the symmetrization of the tensor $\operatorname{Tr}(A_i A_j A_k)$. Its value on the diagonal $(z,z,z)$ has absolute value at most $d(z^*Hz)^{3/2}$ by (1). Polarization gives
$$
                  |S_{ijk}|\le C d\sqrt{H_{ii}H_{jj}H_{kk}}.
$$
Indeed normalize the three arguments in the seminorm and extract the coefficient of their three distinct formal parameters from the cubic on the unit polydisc. Null directions follow by adding arbitrarily small multiples of the identity to $H$. The sum of these squared bounds for tuples including an index other than one is $O(d)$ by (5). The remaining entry satisfies
$$
    |\operatorname{Tr} B^3|\le |\operatorname{Tr} B|
                     +\sum_j|\lambda_j|\,|1-\lambda_j^2|
                             \le 3\sqrt d .
$$
Thus $\|S\|_{\rm HS}^2=O(d)$.

There are two cyclic orders on three positions. Their tensors have squared norm $\operatorname{Tr}_{\rm op} E^3$ and inner product $\operatorname{Tr}(Q-I)^3$ by expanding (3). Their average is $S$. Consequently
$$
             2\|S\|_{\rm HS}^2
                 =\operatorname{Tr}_{\rm op}E^3+\operatorname{Tr}(Q-I)^3.
$$
The last trace is $O(d^{3/2})$ in absolute value. Indeed expand about $2$ in the positive group and zero in the negative group of (6). The constant term is $n_+-n_-=d$, the linear errors are $O(d^{3/2})$ by Cauchy–Schwarz, and the sums of squares and absolute cubes are $O(d)$ and $O(d^{3/2})$ respectively. This proves the first bound. The second follows by binomial expansion using $a<d$ and $m=d^2+O(d)$ from (2) and (4). $\square$

**Proposition 2.** Under the same hypothesis the smallest member $\theta$ of the nonnegative group in (6), possibly zero, satisfies
$$
          \operatorname{Tr}_{\rm op}T^3\ge\frac{d^3\theta^2}{4}.
                                                                    \tag{7}
$$
In particular some member of that group must be $O(d^{-1/2})$, despite (6).

**Proof.** We give the argument for $D>0$. For a singular $D$ add a small depolarizing map to $T$, retaining the identity as one Kraus matrix. The estimate below applies independently of (1) as long as that identity Kraus is present, and passes to the limit by continuity.

There is an invertible $Z$ with $Z F Z^*=F$ such that $D_0=Z^{-1}D Z^{-*}$ commutes with $F$ and on its positive sector $P=(I+F)/2$ is at least $\theta I$. Indeed let $U$ be unitary with $U^* D^{1/2}F D^{1/2}U=F L$ for $L>0$ commuting with $F$, the absolute eigenvalues assigned to their respective sign sectors. Take $Z=D^{1/2}U L^{-1/2}$. Then $Z^* F Z=F$, equivalently $Z F Z^*=F$, and $D_0=L$.

Put $L_i=Z^{-1}(I\otimes K_i)Z$. The identities
$$
                 \sum_i L_i F L_i^*= D_0,\qquad
                 \sum_i L_i^* F L_i= F D_0 F
$$
follow from the corresponding formulas before changing coordinates, where the first right hand side is $D$ and the second $F D F$. Both are positive. The first implies that the sum of squared Hilbert–Schmidt norms of $L_i P$ is at least half that of the $L_i$, by tracing. The second, compressed to $P$ and traced, implies the same factor for passing from $L_i P$ to $P L_i P$. Consequently
$$
                 \sum_i\|P L_i P\|_{\rm HS}^2
                           \ge\tfrac14\sum_i\|L_i\|_{\rm HS}^2 .
$$
Writing $D_2=J(T^2)^{\Gamma_{\rm in}}=(\mathrm{id}\otimes T)(D)$, we obtain
$$
 \begin{aligned}
   \operatorname{Tr}_{\rm op}T^3
    &=\operatorname{Tr}(D_2 F D F)\\
    &=\sum_i\operatorname{Tr}(L_i D_0 L_i^* F D_0 F)\\
    &\ge\theta^2\sum_i\|P L_i P\|_{\rm HS}^2 .
 \end{aligned}
$$
The first equality follows directly by expanding (3) for $T^2$ and $T$; the second follows by the change preserving $F$.

It remains to prove $\sum_i\|L_i\|_{\rm HS}^2\ge d^3$. The simultaneous similarity of the $L_i$ to $I\otimes K_i$ gives a common flag of invariant subspaces with $d$ successive quotients of dimension $d$, each induced tuple simultaneously similar to $(K_i)_i$. In an orthonormal basis adapted to this flag the sum of squared norms is at least that of the diagonal blocks. Each diagonal tuple still represents a PPT map and includes $I$. Its partially transposed Choi matrix $D'$ has
$$
 \operatorname{Tr}D'\ge\operatorname{Tr}(D' F)
            =\sum_i|\operatorname{Tr} K_i|^2\ge d^2 .
$$
This is exactly the required lower bound on each block. $\square$

The outstanding issue in this approach is how to use the simultaneous restrictions on all but $O(d)$ positive directions, rather than the weakest single one. Discarding a small number of directions in the indefinite change of coordinates can remove a large amount of the Hilbert–Schmidt mass.


## 3. A vertical contour resolves all sufficiently large dimensions

**Theorem 3.** There exists an absolute $d_0$ such that for every $d\ge d_0$, every PPT state on $\mathbb C^d\otimes\mathbb C^d$ has Schmidt number at most $d-1$.

The obstruction in §2 can be bypassed by working with a whole family of indefinite forms. The family is chosen so that integration splits the underlying space into two approximately equal pieces, *exactly* removing interactions between them. This improves a positive inertia bound by a factor approaching two. The nonnormality of the Kraus matrices is immaterial, including for the interior resolvent bounds needed in the proof.

Assume a counterexample and take the normalization in §1. Let $B=A_1$. Use the tail seminorm
$$
           |x|_H^2=(0,x)^* H(0,x),\qquad X(x)=\sum_{i>1}x_i A_i .
$$
All $O(\cdot)$ constants below are absolute. We work at $d$ sufficiently large.

### The contour

Choose $\tau\in[-1/4,1/4]$ so that every eigenvalue $\lambda_j$ of $B$ has
$$
                 |\operatorname{Re}\lambda_j-\tau|\ge1/16 .
$$
Indeed at most two have $|\operatorname{Re}\lambda_j|\le1/2$, by the bound on $\sum_j(1-\operatorname{Re}\lambda_j^2)$ from §1. Write $\sigma_j=\operatorname{sign}(\operatorname{Re}\lambda_j-\tau)$ and let $p,q$ count the two signs. Then
$$
       \sum_j|\lambda_j-\sigma_j|^2=O(1),\qquad
                  p,q=d/2+O(\sqrt d).                               \tag{8}
$$
The first assertion follows by factoring $\lambda_j^2-1$, since $|\lambda_j+\sigma_j|\ge3/4$. The second follows by summing and using $|\operatorname{Tr} B|<\sqrt d$.

For $z=\tau+it$ put
$$
 R_z=(B-zI)^{-1},\qquad
 U_z=D^{1/2}(R_z\otimes R_z^*)F D^{1/2},\qquad
 U=\int_{\mathbb R} U_{\tau+it}\,dt .
$$
These matrices are Hermitian, and the integral converges absolutely for each fixed tuple.

**Lemma 4.** The number of positive eigenvalues of $U$ is at most
$$
                 \frac{p(p+1)+q(q+1)}2=\frac{d^2}{4}+O(d).
                                                                    \tag{9}
$$

**Proof.** We can omit the outer congruence by $D^{1/2}$ for this upper bound. Under a similarity $B\mapsto S B S^{-1}$ the remaining integrand changes by congruence with $S\otimes S^{-*}$. First assume $B$ diagonalizable and work with its diagonal form. The matrix interchanges the coordinates $(j,k)$ and $(k,j)$ with integrated weights
$$
         \int_{\mathbb R}
          \frac{dt}{(\lambda_j-\tau-it)(\overline{\lambda_k}-\tau+it)} .
$$
For opposite signs both poles lie in the same half-plane, so the weight is zero by closing in the other half-plane. Each remaining unordered pair contributes at most one positive eigenvalue, as does each diagonal coordinate. This proves (9). For general $B$ approximate by diagonalizable matrices without changing $p,q$. The integral without the outer congruence is continuous locally off the contour spectrum, by uniform continuity on compact $t$-intervals and a uniform $O(|t|^{-2})$ tail in a neighborhood of each fixed matrix. The positive index cannot increase at a limit. $\square$

### Resolvents inside the spectral disk

For all indices including zero define
$$
           b_i(z)=\operatorname{Tr} R_z K_i,\qquad
           C_{ij}(z)=\operatorname{Tr} R_z K_i R_z K_j.
$$
The formulas (3) applied to the Kraus tuple $(R_z K_i)_i$ give
$$
         \operatorname{Tr}U_z=\|b(z)\|^2,\qquad
                  \|U_z\|_{\rm HS}^2=\|C(z)\|_{\rm HS}^2 .           \tag{10}
$$
In fact $U_z$ and $(I\otimes R_z)D(I\otimes R_z^*)F$ have the same characteristic polynomial, by cyclic interchange of factors.

**Lemma 5.** Put $w_0=w_1=1$ and $w_i=\sqrt{H_{ii}}$ for $i>1$. Uniformly along the contour,
$$
                   |C_{ij}(z)|\le \frac{C d}{1+t^2}\,w_i w_j        \tag{11}
$$
with an absolute constant $C$.

**Proof.** First consider $|t|\le8$ and allow $z$ to vary within $1/32$ of that portion of the contour. In particular $z$ is bounded away from the spectrum of $B$ and from $\pm1$.

Write $h(x)=(1,0)^* H(0,x)$. Comparing (1) with the second power sum gives
$$
 H_{11}+2\operatorname{Re} h(x)+|x|_H^2
      \ \ge\ \frac{|\operatorname{Tr}(B+X(x))^2|}{d}
      \ \ge\ \frac{s_1}{d}-|x|_H^2 .
$$
Here $\operatorname{Tr}BX(x)=0$ by the choice of coordinates and we used (1) on $X(x)$. Optimizing over complex scalar multiples of $x$ gives
$$
              |h(x)|\le\sqrt{2(H_{11}-s_1/d)}\, |x|_H
                              \le 2|x|_H/\sqrt d .
$$
Consequently for $|x|_H\le d^{-1/2}$ all eigenvalues $\mu_j$ of $B+X(x)$ satisfy
$$
  |\mu_j|^2\le 1+5/d,\qquad
        \sum_j(1-\operatorname{Re}\mu_j^2)\le3,\qquad
        \sum_j|\mu_j^2-1|^2=O(1).                                  \tag{12}
$$
The middle bound follows from the same second power sum and (5). For the last use $|\mu_j^2-1|^2=|\mu_j|^4+1-2\operatorname{Re}\mu_j^2$.

For each allowed $z$ choose a cubic polynomial $P_z$ matching values and first derivatives of $\log(u-z)$ at $u=1,-1$. Use local logarithms with bounded imaginary parts there. This is ordinary Hermite interpolation with fixed nodes, so the coefficients are uniformly bounded. Uniformly on $|u|\le 2$,
$$
     \log|u-z|-\operatorname{Re}P_z(u)\ \le\ C|u^2-1|^2,
$$
and the reverse lower bound $-C|u^2-1|^2$ holds if $|u-z|\ge1/32$. Indeed near either node use Taylor expansion with bounded second derivatives. Away from the nodes the right hand weight is bounded below and the required one-sided bounds hold directly.

It follows from (12) that the holomorphic function
$$
     f(x)=\det(B+X(x)-zI)\exp[-\operatorname{Tr}P_z(B+X(x))]
$$
is bounded by an absolute constant on $|x|_H\le d^{-1/2}$, and $|f(0)|$ is bounded below by a positive absolute constant. In particular at zero the first and second directional derivatives of $\log f$ are bounded by
$$
        C\sqrt d\,|x|_H,\qquad C d\,|x|_H |y|_H
$$
respectively. These bounds follow by Cauchy estimates on the first two derivatives of $f$, using two parameters for the mixed derivative, then differentiating $\log f$ at zero. No nonvanishing assumption throughout the ball is needed. For null directions apply the estimates with arbitrarily large parameter radii in those directions.

The subtracted trace polynomial is bounded by $Cd$ on the larger ball $|x|_H\le1$, since (1) then places the entire spectrum of $B+X(x)$ in $|u|\le2$. Its first and mixed second derivatives at zero are therefore bounded by $Cd |x|_H$ and $Cd |x|_H |y|_H$. Adding back and using the derivatives of $\log\det$ gives
$$
        |b_i(z)|\le Cd w_i,\qquad
                  |C_{ij}(z)|\le Cd w_i w_j\quad (i,j>1).
$$
For an index in $\{0,1\}$ use $C_{0i}(z)=b_i'(z)$ and $C_{1i}(z)=b_i(z)+z b_i'(z)$, applying Cauchy's estimate on the allowed neighborhood of the contour. The leading two by two block is bounded directly by summing over the spectrum of $B$.

For $|t|>8$ use perturbations $V=B+u I+vB+X(x)$ with $|u|,|v|,|x|_H\le1$. Their spectral radii are at most four by (1) and the triangle inequality in the coefficient seminorm. Consequently
$$
        -\sum_{k\ge2}\frac{\operatorname{Tr} V^k}{k z^k}
$$
has absolute value at most $Cd/|z|^2$. This differs locally from $\log\det(V-zI)$ by an affine function in the parameters, by summing the scalar logarithm series over the eigenvalues. Its second derivatives at the origin give (11) by Cauchy estimates. $\square$


### The contradiction

Let $r_\pm=(\pm1-z)^{-1}$, $a_\pm=|r_\pm|^2$ and $v_\pm=(1,\pm1)^T$. We have the following approximations to the leading blocks:
$$
\begin{aligned}
  b_{\{0,1\}}(z)
       &=\tfrac d2(r_+ v_+ + r_- v_-)
                           + O\big(\sqrt d/\sqrt{1+t^2}\big),\\
  C_{\{0,1\},\{0,1\}}(z)
       &=\tfrac d2(r_+^2 v_+ v_+^T+r_-^2 v_- v_-^T)
                           + O\big(\sqrt d/(1+t^2)\big).
\end{aligned}
$$
Indeed sum the vector $(1,\lambda_j)^T/(\lambda_j-z)$ or its transpose square over the eigenvalues with algebraic multiplicity. Replacing each $\lambda_j$ by $\sigma_j$ gives the claimed errors by (8) and the uniform lower bounds on $|\lambda_j-z|,|\sigma_j-z|$ by a constant times $\sqrt{1+t^2}$. Then replace the two multiplicities by $d/2$ using (8) again.

By (11) and $\sum_{i>1}w_i^2<2/d$, all entries of $C(z)$ outside the leading block together have Hilbert–Schmidt norm $O(\sqrt d/(1+t^2))$. Thus from (10) and $v_+\perp v_-$,
$$
\begin{aligned}
  \operatorname{Tr} U_z
       &\ge \tfrac{d^2}{2}(a_++a_-)-O\big(d^{3/2}/(1+t^2)\big),\\
  \|U_z\|_{\rm HS}
       &\le d\sqrt{a_+^2+a_-^2}+O\big(\sqrt d/(1+t^2)\big).
\end{aligned}                                                       \tag{13}
$$
The positive numbers $a_+,a_-$ are within a factor $25/9$ of each other. Hence $\sqrt{a_+^2+a_-^2}\le\kappa(a_++a_-)$ for some absolute $\kappa<1$.

Put $L=\int_{\mathbb R}(a_++a_-)\,dt$, bounded above and below by positive constants. Integrating (13), using the triangle inequality for the norm, and applying (9) to the integral gives
$$
  \frac{d^2}{2}L-O(d^{3/2})
     \le\operatorname{Tr}U
     \le \sqrt{d^2/4+O(d)}\,\|U\|_{\rm HS}
     \le \kappa\frac{d^2}{2}L+O(d^{3/2}).
$$
This is impossible for sufficiently large $d$. Theorem 3 follows. $\square$

The proof uses no compactness argument over increasing dimensions. All estimates can be made effective. Obtaining a useful small cutoff or removing the dimension restriction is a separate problem.


## 4. A quantitative neighborhood of the PPT cone

The comparison is stable even when the partially transposed state is no longer positive. The natural control here is a two-sided comparison of the *original* states. This works on singular faces as well.

**Theorem 6.** For some absolute $c>0$ and all sufficiently large $d$, if $J$ is PPT on $\mathbb C^d\otimes\mathbb C^d$ then
$$
        J\ \le\ Y\ \le\ (1+c(\log d)/d)J
             \quad\Longrightarrow\quad
                 \operatorname{SN}(Y)\le d-1 .                      \tag{14}
$$
No trace normalization is imposed. Equivalently one can allow the entire relative interval after multiplication by any common positive scalar.

We first prove the stronger bound on (1). For a PPT tuple containing $K_0=I$, every spectral majorant in (1) has
$$
                      \operatorname{Tr}H>1+c(\log d)/d               \tag{15}
$$
for all sufficiently large $d$.

**Proof of (15).** Suppose $\operatorname{Tr}H\le1+L/d$ for $1\le L\le\log d$. We track losses of at most $\exp(O(L))$ in the proof of Theorem 3. First $\sum s_i\le d+L$, so (4) gives
$$
 m\ge d^2-2d,\qquad a=O(dL),\qquad s_1\ge d-O(L),
                 \qquad\sum_{i>1}H_{ii}=O(L/d).
$$
The last two estimates use $s_1\ge m/\sum s_i$ and $H_{11}\ge s_1/d$. Each $|\lambda_j|^2\le1+L/d$, and $\sum_j|1-\lambda_j^2|^2=O(L)$. There are $O(L)$ exceptional eigenvalues with $|\operatorname{Re}\lambda_j|\le1/2$.

Choose $\tau$ in $[-1/4,1/4]$ so that
$$
     \sum_{\text{exceptional }j}
            \log^+\frac1{|\tau-\operatorname{Re}\lambda_j|}=O(L).
$$
Such a choice exists by averaging, since the integral of the positive part of the logarithm of inverse distance is uniformly bounded for each point. Thus all distances to the contour exceed $\exp(-C L)$ for a fixed $C$, with a bound on their *total* logarithmic loss as well. The same holds with a possibly larger constant for a tube of radius $\tfrac12\exp(-C L)$ about the contour. The argument for (8) gives
$$
     \sum_j|\lambda_j-\sigma_j|^2=O(L),\quad
                   p,q=d/2+O(\sqrt{dL}).
$$
In particular the positive index in (9) is now at most $d^2/4+O(dL)$.

In Lemma 5 we have $|h(x)|\le C\sqrt{L/d}\,|x|_H$ by the same optimization, so on $|x|_H\le d^{-1/2}$ the bound (12) becomes
$$
 |\mu_j|^2\le1+O(L/d),\qquad
                      \sum_j|\mu_j^2-1|^2=O(L).
$$
For the bounded portion of the contour and its tube the same Hermite normalization gives $|f(x)|\le\exp(O(L))$ and $|f(0)|\ge\exp(-O(L))$. To check the lower bound, eigenvalues away from the exceptional set admit the previous Taylor comparison with an absolute constant. At each exceptional eigenvalue the loss in the logarithm is at most a constant plus the positive part of the logarithm of inverse distance, whose total we controlled. Thus the Cauchy estimates including the $z$-derivative change (11) by a factor at most $\exp(O(L))$. At infinity the power series estimate still applies, with the bound on the spectral radius of $V$ increased from four to five for large $d$.

The errors in the two leading-block approximations and the tail norm estimate now increase by factors at most $\exp(O(L))$, by the distance and multiplicity estimates. The two error terms in (13) are thus at most
$$
        \frac{\exp(O(L))}{1+t^2}d^{3/2},\qquad
        \frac{\exp(O(L))}{1+t^2}\sqrt d
$$
respectively. The fixed $\kappa<1$ is unchanged. The contradiction still holds if $L=c\log d$ for a sufficiently small absolute $c>0$. This proves (15). $\square$

**Proof of (14).** Factor $J=VV^*$ with independent columns. Then $Y=V R V^*$ for $I\le R\le (1+c(\log d)/d)I$ by the assumed comparison. If $Y$ has Schmidt number $d$, separate $R$ from the closed cone generated by $zz^*$ for which $Vz$ reshapes to a singular matrix, as in §1. The separating form $W$ has $\operatorname{Tr}(WR)<0$ and exactly one negative eigenvalue. Use unitary coordinates on the columns of $V$ and normalize to $W=(-1)\oplus H$. The bound on $R$ gives $\operatorname{Tr} H<1+c(\log d)/d$. The negative column reshapes to an invertible Kraus matrix of $J$, so an output filter makes it $I$. The form still tests singularity in the new tuple. The derivation of (1) now contradicts (15). $\square$

**Corollary 7.** There is an absolute $C$ such that every composition of at least $C2^d$ PPT maps with all system dimensions at most $d$ is entanglement breaking.

**Proof.** In the recursion of [Theorem A](ppt-uniform.md) take $b_d=1$ for all sufficiently large $d$, by Theorem 3. Thus from some fixed dimension onwards $N(d)+1=2(N(d-1)+1)$. The companion proof supplies a finite starting value even if exceptional small dimensions admit maximal Schmidt number. $\square$

