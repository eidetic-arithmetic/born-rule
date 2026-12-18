# Averaging derivatives of the determinant along PPT pencils

Research manuscript, 13 December 2026. We strengthen the quantitative version of the Christandl–Müller-Hermes–Wolf theorem in [ppt-maximal.md](ppt-maximal.md), §4. All matrices are complex. Write $\|\cdot\|_2$ for Hilbert–Schmidt norm.

**Theorem 1.** There is an absolute $c>0$ such that, in all sufficiently large dimensions $d$, a PPT Kraus tuple
$$
              K_0=I,\quad K_1,\ldots,K_r\in M_d
$$
and a positive semidefinite form satisfying
$$
     \operatorname{spr}\left(\sum_{i=1}^r x_iK_i\right)^2
                               \le x^* Hx\qquad (x\in\mathbb C^r)       \tag{1}
$$
necessarily have $\operatorname{Tr}H>1+c/\log d$. Consequently every PPT $J$ on $\mathbb C^d\otimes\mathbb C^d$ satisfies
$$
              J\le Y\le(1+c/\log d)J
                \quad\Longrightarrow\quad \operatorname{SN}(Y)<d .    \tag{2}
$$
The implication from (1) to (2) is exactly the last separation argument of Theorem 6 of [ppt-maximal.md](ppt-maximal.md). In particular it holds for singular $J$ and arbitrary normalization.

The gain from $\log d/d$ to $1/\log d$ comes from changing where we evaluate a Jacobian and its derivative. The vertical line in the earlier argument could be chosen after the distinguished matrix $B$ was fixed. Here we move $B$ itself in a random direction in coefficient space. A single further complex parameter tests the entire Hessian, by conditioning a pair of independent Gaussian directions on their value at that parameter. We can then afford many poles in the middle of the spectrum.

## 1. Two derivative tests

For bounded open boxes $V\Subset V'$ in $\mathbb C^3$ write $\mathcal L$ for Lebesgue measure and $\|u\|_{1,\infty;V}=\sup_{t>0}t\mathcal L(V\cap\{|u|>t\})$. Write $\partial_i$ for the complex derivative. For a locally holomorphic logarithm $f$ one has $2\partial_i\operatorname{Re}f=f_i$.

**Lemma 2.** Suppose $u$ is the logarithm of the absolute value of a nonzero holomorphic function on $V'$ minus the real part of a holomorphic function. For the classical derivatives off the zero set,
$$
 \sum_i\|\partial_i u\|_{L^1(V)}
     +\sum_{i,j}\|\partial_i\partial_j u\|_{1,\infty;V}
                          \le C_{V,V'}\|u\|_{L^1(V')}.                \tag{3}
$$

**Proof.** It suffices by polarization to test second derivatives along coordinate lines and sums of two coordinate directions. Use a finite covering of $\overline V$ by product boxes with disks in that direction admitting slightly larger concentric disks inside $V'$. Slice, omitting identically zero restrictions of the holomorphic function, which occur on a null set. In a disk the distributional Laplacian of the restriction is a positive point measure given by $2\pi$ times zero multiplicities. Its mass in a slightly smaller disk is bounded by a constant times the original $L^1$ norm by testing against a fixed cutoff. Subtract the logarithmic potential of this restricted measure, with the convention $\Delta\log|z|=2\pi\delta_0$, leaving a harmonic function in the smaller disk. Both summands have controlled $L^1$ there by local integrability of $\log|z|$. Interior estimates bound the harmonic derivatives on the innermost disk. For the potential, the first derivative kernel is locally integrable and the second complex derivative kernel is a constant times $1/z^2$. The latter satisfies the weak $(1,1)$ Calderón–Zygmund inequality in the plane. The version off the atoms for finite point measures follows directly by smoothing the atoms and taking pointwise limits there. Integrate the first derivative estimates and the second derivative distribution functions over the complementary coordinates. $\square$

Here is the probabilistic test. Let $x,y$ be independent vectors of any common finite dimension $n$, with independent standard circular complex Gaussian coordinates of second moment one. At fixed $|s|\le1$ put $v=x+sy$. Conditioned on $v$, one has
$$
                 y=\frac{\bar s}{1+|s|^2}v+
                                      \frac{\xi}{\sqrt{1+|s|^2}},
$$
with $\xi$ standard circular Gaussian independent of $v$.

**Lemma 3.** For any linear form $l$ and complex symmetric matrix $M$, measurable given $v$, the conditional probabilities
$$
     \mathbb P\left\{|l(y)|\ge c_0\|l\|_2\mid v\right\},
     \qquad \mathbb P\left\{|y^T M y|\ge c_0\|M\|_2\mid v\right\}
$$
are bounded below by an absolute $c_0>0$, uniformly in $n$.

**Proof.** For the first or second degree polynomial $P(\xi)$ in question, the top homogeneous part alone has squared Gaussian norm at least $\|l\|_2^2/2$ or $\|M\|_2^2/2$, by independence and circular symmetry. Different degrees are orthogonal. The fourth moment is at most an absolute constant times the squared second moment, for example by Gaussian hypercontractivity in degree two. Equivalently, a homogeneous polynomial with symmetric coefficient tensor $A$ of degree $j$ has squared norm $j!\|A\|_2^2$, and the coefficient tensor of its square is the orthogonal symmetrization of $A\otimes A$. Sum over $j=0,1,2$ by the triangle inequality. Apply Paley–Zygmund. $\square$

## 2. Moving the reference matrix

Suppose $\operatorname{Tr}H\le1+\epsilon$ with $1/d\le\epsilon\ll1$. Make a unitary change on the nonidentity Kraus coordinates so the matrix $(\operatorname{Tr}K_iK_j)_{i,j\ge1}$ is diagonal with decreasing nonnegative entries $s_i$ by Takagi factorization. Write $B=K_1$, $X(x)=\sum_{i\ge2} x_i K_i$ and $|x|_H^2=(0,x)^* H(0,x)$. The trace and inertia argument (2)–(4) of [ppt-maximal.md](ppt-maximal.md) gives
$$
 \sum s_i\le d(1+\epsilon),\qquad
 \sum s_i^2\ge \frac{d-1}{d+1}
        \left(d^2+2\sum_{i\ge1}|\operatorname{Tr}K_i|^2\right).
$$
In particular
$$
 s_1\ge d(1-C\epsilon),\quad
 \sum_{i\ge2}H_{ii}\le C\epsilon,\quad
                    |\operatorname{Tr} B|\le C\sqrt\epsilon\,d .      \tag{4}
$$
Also
$$
          |(1,0)^*H(0,x)|\le C\sqrt{\epsilon}\,|x|_H .                \tag{5}
$$
Indeed $\operatorname{Tr}BX(x)=0$ and (1) imply $(1,x)^* H(1,x)\ge s_1/d-|x|_H^2$. Optimize on the complex line through $x$.

Fix a large absolute $T>10$, to be chosen independently of $\epsilon$ and $d$. Use complex coordinates $(b,s,z)$ and boxes
$$
 V:\quad |b-1|<1/10,\quad |s|<1,\quad
                  |\operatorname{Re}z|<1/4,\quad |\operatorname{Im}z|<T ,
$$
with $V'$ given by $1/5,2,1/2,T+1$ in place of the four bounds. Products of disks and rectangles here qualify as boxes for Lemma 2. Consider
$$
 G=bB+X(x+sy),\qquad R=(G-zI)^{-1},
$$
for $x,y$ as in Lemma 3 in the tail coordinates. First make the deterministic restriction
$$
                      |x|_H+|y|_H\le L\sqrt\epsilon                  \tag{6}
$$
for a large fixed $L$. All constants below may depend on $T,L$. On $V'$, if $\lambda_j$ are the eigenvalues of $G$ and $\nu_j=\lambda_j/b$, one has
$$
       |\nu_j|^2\le1+O(\epsilon),\qquad
       \sum_j|1-\nu_j^2|^2=O(\epsilon d),\qquad
       \left|\sum_j\nu_j\right|=O(\sqrt\epsilon\, d).
$$
Use (5) in (1), then $\operatorname{Re}\operatorname{Tr}(G/b)^2\ge s_1-O(\epsilon d)$ and the identity $|1-\nu^2|^2=1+|\nu|^4-2\operatorname{Re}\nu^2$. For the last inequality apply (1) to the tail alone and use (4). Assign each $\nu_j$ to its nearer sign $\sigma_j=\pm1$ with either convention on ties. Thus
$$
     \sum|\lambda_j-\sigma_j b|^2=O(\epsilon d),\qquad
              \#\{\sigma_j=1\}=d/2+O(\sqrt\epsilon\,d).               \tag{7}
$$
Only $O(\epsilon d)$ eigenvalues can switch sides in this count when using $\operatorname{Re}\lambda_j>\tau$, $|\tau|\le1/4$.

Define the model and actual local logarithms
$$
       f_0=\frac d2\big(\log(b-z)+\log(-b-z)\big),\qquad
                             f=\log\det(G-zI).
$$
Only derivatives of $f$ will matter. On $V'$ choose bounded holomorphic logarithms at $b-z,-b-z$, possible by their separated real parts. Let $P_{b,z}(u)$ be the cubic Hermite interpolant to $\log(u-z)$ and its first $u$-derivative at $u=\pm b$ using these choices. Its coefficients are uniformly bounded and holomorphic. Put $h=\operatorname{Tr}P_{b,z}(G)$.

By (7), $|h-f_0|=O(\sqrt\epsilon\, d)$ on $V'$. Indeed the sum of the displacements is bounded by Cauchy–Schwarz, and the imbalance costs the same order. More importantly,
$$
              \|\operatorname{Re}(f-h)\|_{L^1(V')}=O(\epsilon d).      \tag{8}
$$
For eigenvalues within a small fixed radius of either node this follows from quadratic Taylor remainder uniformly on $V'$. There are only $O(\epsilon d)$ other eigenvalues at each $b,s$. For each of those, integrate $|\log|\lambda_j-z||$ in the bounded $z$ rectangle, which costs a bounded constant since the logarithm is locally integrable uniformly over bounded translates. The eigenvalues do not depend on $z$. This last observation avoids any spectral gap hypothesis inside the strip.

Consequently by Cauchy estimates on $h-f_0$ and Lemma 2 on (8), first derivatives of $f-f_0$ are $O(\sqrt\epsilon\,d)$ in $L^1(V)$. For each second derivative $Z$ of $f-f_0$,
$$
      \mathcal L\{(b,s,z)\in V:|Z|>t\}
                              \le C\epsilon d/t
           \quad\text{for }t\ge C\sqrt\epsilon\,d .                  \tag{9}
$$
These estimates hold for each fixed $x,y$ satisfying (6).
## 3. A typical vertical line sees the full Kraus list

Use the leading gradient and the full symmetric Hessian coordinates
$$
 g_i=\operatorname{Tr}R K_i\quad (i=0,1),\qquad
 C_{ij}=\operatorname{Tr}R K_i R K_j\quad (0\le i,j\le r).
$$
Write $v_\pm=(1,\pm1)^T$, $r_\pm=(\pm b-z)^{-1}$, and extend matrices on the first two coordinates by zero when necessary. The models are
$$
     g^0=\tfrac d2\sum_{\pm}r_\pm v_\pm,\qquad
                     C^0=\tfrac d2\sum_\pm r_\pm^2 v_\pm v_\pm^T .
$$
These are the gradient and negative Hessian of $f_0$ in the coordinates $(-z,b)$, just as $g$ and the leading block of $C$ are those of $f$. Define
$$
        A=\|g-g^0\|_2,\qquad E=\|C-C^0\|_2.
$$
Take $b,s$ uniform on the disks of $V$, $\tau$ uniform on $(-1/4,1/4)$ and $x,y$ as above, independently. Use $z=\tau+it$ and let
$$
                 \mathcal E=\{|x+sy|_H\le L_0\sqrt\epsilon\}
$$
with $L_0$ a fixed constant such that $\mathbb P(\mathcal E)>9/10$, possible by (4) and the second moment. Then
$$
 \begin{split}
 \mathbb E\,1_{\mathcal E}\int_{-T}^T A\,dt&\le C\sqrt\epsilon\, d,\\
 \mathbb E\,1_{\mathcal E}\int_{-T}^T 1_{\{E>u\}}\,dt
        &\le C\epsilon d/u\qquad (u\ge C\sqrt\epsilon\,d).           \tag{10}
 \end{split}
$$

Indeed condition at fixed $b,s,z$ on $v=x+sy$. Given $v$, $A,E$ and all their matrix entries are fixed. On $\mathcal E$ the conditional probability of failure of (6) can be made less than $c_0/2$ by choosing $L$ sufficiently large in terms of $L_0,c_0$. Use Lemma 3's conditional vector formula, $x=v-sy$, (4) and Markov's inequality. Thus the leading derivatives are detected with conditional probability at least $1-c_0/2$ while (6) holds. For the remaining components decompose the error matrix into its leading block, the two tail rows indexed by $0,1$ together with their transposes, and the tail square. If $E>u$, one of those blocks has Hilbert–Schmidt norm at least a fixed multiple of $u$, hence some leading entry is that large or the same is true of the norm of one tail row or the tail square. The respective row and square tests are
$$
    \sum_{j\ge2}C_{ij}y_j,\qquad
                \sum_{i,j\ge2} C_{ij}y_i y_j .
$$
They are up to sign the mixed or pure $s$ derivatives of $f-f_0$. By Lemma 3 at least one of the finitely many second derivative tests has conditional probability at least $c_0/2$ of exceeding a fixed multiple of $u$ in absolute value while (6) holds. Integrate and use the deterministic estimates of §2 on (6), first fixing $x,y$ there. This proves (10). In particular the initial deterministic restriction on both vectors was removed without any constant exceptional probability in the tail bound.

To pass from (10) to an ordinary integral we only need a polynomial truncation, irrespective of the operator norms of the original Kraus matrices. With probability $1-O(d^{-2})$ we have
$$
              \min_j|\operatorname{Re}\lambda_j-\tau|\ge d^{-3}
$$
by conditioning on $G$. On this event $C-C^0$ on $[-T,T]$ has a common polynomial denominator $q$ of degree at most $2d+4$, with polynomial matrix numerator of the same degree bound, by the adjugate formula. Every root of $q$ is at distance at least $d^{-3}$ from the interval. Thus on any subinterval of length $d^{-4}$ the ratio between maximum and minimum of $|q|$ is bounded absolutely, by integrating $|q'/q|\le(2d+4)d^3$.

Suppose $\max E>d^{10}$. Choose an interval of length $d^{-4}$ containing a maximizer. Test the numerator by a linear functional of Hilbert–Schmidt dual norm one attaining its norm at that maximizer. The resulting scalar polynomial has maximum modulus at most a constant times its modulus there. Markov's polynomial inequality after rescaling the interval bounds its derivative by $C d^6$ times that modulus. Thus $E>c_1 d^{10}$ on a set of length at least $c_1d^{-6}$ for some absolute $c_1>0$. By (10) the probability of this on $\mathcal E$ is $O(d^{-3})$. In particular with probability greater than $4/5$ for large $d$, $\mathcal E$ holds, the contour is free of poles and $\max E\le d^{10}$.

Integrating (10) up to this truncation and using Markov's inequality yields a choice of $b,s,x,y,\tau$ with those three properties and
$$
        \int_{-T}^T(A+E)\,dt
                         \le C d\big(\sqrt\epsilon+\epsilon\log d\big).
                                                                    \tag{11}
$$
For this choice $G$ satisfies (7), since $|v|_H\le L_0\sqrt\epsilon$ suffices for that estimate.

## 4. The inertia contradiction

We give the last comparison to make explicit why a Hessian estimate in the first power of the norm is enough. Let $D$ be the partially transposed Choi matrix of the original tuple, $F$ the swap and
$$
    U_z=D^{1/2}(R\otimes R^*)F D^{1/2},\qquad
                      U=\int_{-\infty}^{\infty}U_{\tau+it}\,dt .
$$
These are Hermitian. By Lemma 4 and (10) of [ppt-maximal.md](ppt-maximal.md), applied using the matrix $G$ in the resolvent, one has
$$
   n_+(U)\le\frac{p(p+1)+q(q+1)}2,\qquad
       \operatorname{Tr}U_z\ge\|g\|_2^2,\qquad
                             \|U_z\|_2=\|C\|_2,
$$
where $p,q$ count eigenvalues of $G$ on either side of the vertical line. In particular $\sqrt{n_+(U)}\le d/2+O(\epsilon d)$ by (7). The trace and norm formulas involve the original Kraus tuple because the filtered tuple is $(R K_i)_i$ regardless of which reference matrix determines $R$. The positive index bound uses that on two opposite sides the scalar resolvents have zero cross integral by residues.

For $|t|>T$, we have $\|C\|_2\le C_*d/t^2$ with an absolute $C_*$ independent of $T,L_0,L$ once $\epsilon$ is sufficiently small. Indeed the spectral radii of $G+uI+wB+X(h)$ for $|u|,|w|,|h|_H\le1$ are at most five by (1) and $\mathcal E$. In the power series of the log determinant at infinity the terms of order at least two therefore have sum bounded by $Cd/t^2$, and the other terms are affine or constant. Extract the mixed derivatives by Cauchy in two directions, with bounds
$$
                 |C_{ij}|\le C d\,w_iw_j/t^2,\qquad
    w_0=w_1=1,\quad w_i=\sqrt{H_{ii}}\quad(i\ge2).
$$
One may use arbitrarily large radii in null directions. Sum the squares and use (4).

Put $a_\pm=|r_\pm|^2$. The numbers $a_+,a_-$ are within a fixed factor of each other uniformly for $z=\tau+it$ and $|b-1|<1/10$. Hence $\sqrt{a_+^2+a_-^2}\le\kappa(a_++a_-)$ with absolute $\kappa<1$. Since $v_+\perp v_-$,
$$
    \|g^0\|_2^2=\tfrac{d^2}2(a_++a_-),\qquad
                  \|C^0\|_2=d\sqrt{a_+^2+a_-^2}.
$$
Write $L_T=\int_{-T}^T(a_++a_-)\,dt$, bounded above and below by positive absolute constants. On this interval $\|g\|_2^2\ge\|g^0\|_2^2-2\|g^0\|_2 A$ and elsewhere $\operatorname{Tr}U_z\ge0$. Thus for $\eta=\sqrt\epsilon+\epsilon\log d$, (11) yields
$$
 \begin{split}
  \operatorname{Tr} U &\ge \tfrac{d^2}2 L_T-O_{T,L}(d^2\eta),\\
  \|U\|_2 &\le d\kappa L_T+2C_*d/T+O_{T,L}(d\eta).
 \end{split}
$$
This contradicts $\operatorname{Tr} U\le\sqrt{n_+(U)}\,\|U\|_2$ on choosing $T$ sufficiently large, then taking $\epsilon=c/\log d$ with a sufficiently small absolute $c>0$, and $d$ sufficiently large. Theorem 1 follows. $\square$

The remaining logarithm comes entirely from integrating a weak first-moment estimate. An individual simple determinant zero already gives an inverse square pole in one complex variable and so has only such a weak bound. This does not yet show a logarithm is necessary in (1).
