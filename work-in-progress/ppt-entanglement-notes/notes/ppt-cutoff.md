# The maximal Schmidt obstruction down to dimension nine

Research manuscript, December 13, 2026.

**Theorem.** No PPT state on $\mathbb C^d\otimes\mathbb C^d$ has Schmidt number $d$ when $d\ge9$.

This gives a concrete cutoff for [the vertical-contour theorem](ppt-maximal.md). The proof uses only §1 of that manuscript, its identity (10), and Lemma 4. The rest of the proof here is independent of all its asymptotic estimates. We make use of the full complex spectral-radius constraint on the Kraus tuple. Two relevant losses can be computed from a disk automorphism and a scalar logarithmic Hessian estimate. All numerical inequalities at the end are either elementary or certified by a short [rational arithmetic script](ppt-cutoff.py).

## 1. The budget for the contour

Suppose otherwise and take the normalization of §1 of the companion, with
$$
  K_0=I,\quad K_1=\sqrt\beta B,\quad K_i=A_i\ (i>1),\quad \beta=H_{11}.
$$
Thus here $B$ is the *normalized* distinguished matrix, and its eigenvalues $\lambda_j$ have modulus at most one. Define
$$
 \delta=d(1-\beta),\qquad u=d-\operatorname{Tr}B^2,\qquad s=\beta(d-u).
$$
Then $s=s_1>d-2$, $0<\delta<2$, $u\ge0$ and $\sum_{i>1}H_{ii}<\delta/d$. Put $\gamma=(d-1)/(d+1)$. By (2), (4) and the diagonal bounds on the tail in the companion,
$$
 \gamma(d^2+2a)\le m\le s^2+\delta^2,\qquad
                         a=\sum_{i\ge1}|\operatorname{Tr} K_i|^2<d.   \tag{1}
$$
Viewing $s^2+\delta^2$ as a function of $\delta\in[0,2]$ at fixed $u$, it is strictly decreasing. In fact $d-u\ge d-2$ and its derivative is $2\delta-2(1-\delta/d)(d-u)^2/d<0$ for $d\ge9$. Consequently
$$
  u\le d(1-\sqrt\gamma)<1,\qquad
                1-u\ge d\sqrt\gamma-(d-1)
                    =\frac{\gamma}{d\sqrt\gamma+d-1}\ge\frac1{3d}. \tag{2}
$$
Writing $x_j=\operatorname{Re}\lambda_j$, $y_j=\operatorname{Im}\lambda_j$ and $e_j=1-\operatorname{Re}\lambda_j^2$, we have
$$
  \sum e_j=u,\quad x_j^2=1-e_j+y_j^2,\quad 2y_j^2\le e_j .
$$
In particular the imaginary axis is always free of poles. Write $\sigma_j=\operatorname{sign}x_j$ and let $p,q$ count the two signs. Since $1-|x_j|\le1-\sqrt{1-e_j}$ and this last function of $e_j$ is convex and vanishes at zero,
$$
 \sum_j(1-|x_j|)\le 1-\sqrt{1-u}\le u .
$$
This gives $|p-q|\le\sqrt{d/\beta}+u\le \sqrt d+2$ by (1). If $d$ is odd it also gives
$$
                  a\ge\beta|\operatorname{Tr} B|^2
                             \ge(1-2/d)(1-u).                       \tag{3}
$$

## 2. Integral trace and variance

Use $t\in\mathbb R$, $w=\sqrt{1+t^2}$ and let $\mathbb E$ denote integration against $dt/(\pi w^2)$, or equivalently uniform angle $\theta=2\arctan t$. Put
$$
 R=(B-it I)^{-1},\quad C=(I-itB)R,\quad X_i=w R A_i\quad(i>1),
 \qquad L_t=w^2D^{1/2}(R\otimes R^*)F D^{1/2}.
$$
Here $D$ and $F$ are as in the companion. Set $T=\operatorname{Tr}\mathbb E L_t$, $N=p^2+q^2$. The positive index bound of Lemma 4 there gives
$$
                      T^2\le\frac{N+d}{2}\,\mathbb E\|L_t\|_{\rm HS}^2. \tag{4}
$$
Indeed the integral has trace nonnegative by (10) there, the scalar prefactor does not change the inertia of the contour integral, and we used convexity of the squared norm.

Let
$$
 S=\mathbb E|\operatorname{Tr}C|^2,\qquad V=\mathbb E|\operatorname{Tr}C^2-d|^2,\qquad
 A=\mathbb E\sum_{i>1}|\operatorname{Tr}X_i|^2,
$$
$$
 M=\mathbb E\sum_{i>1}|\operatorname{Tr} C X_i|^2,\qquad
 W=\mathbb E\sum_{i,j>1}|\operatorname{Tr} X_i X_j|^2 .
$$
The pair $w R,w R B$ can be unitarily mixed into $I,C$ using the coefficient rows $(-it,1)/w,(1,-it)/w$. The Cayley variables
$$
                 v_j=\frac{1-\sigma_j\lambda_j}{1+\sigma_j\lambda_j}
$$
are strictly inside the unit disk. Each eigenvalue of $C$ is
$$
                \sigma_j\frac{1+v_j e^{i\sigma_j\theta}}
                                     {1-v_j e^{i\sigma_j\theta}} .
$$
Thus $\mathbb E\operatorname{Tr}C=p-q$, giving $d^2+S\ge 2N$, and $\mathbb E\operatorname{Tr}C^2=d$. We claim
$$
 \begin{split}
    T&\ge (1+\beta)(d^2+S)/2+A,\\
    \mathbb E\|L_t\|_{\rm HS}^2&\le 2(d^2+S)+V+2A+2M+W .             \tag{5}
 \end{split}
$$
Use (10) in the companion. For the norm, removing the $\sqrt\beta$ on the second matrix increases the sum of squared mixed traces. Now mix the first two matrices by the given unitary, preserving this sum. This gives exactly the second right side. For the trace, the contribution of the first two matrices without $\sqrt\beta$ is $d^2+S$. It suffices to check $\mathbb E|\operatorname{Tr} wR|^2\ge\mathbb E|\operatorname{Tr} w R B|^2$. By integration of the paired fractions, as in Lemma 4 there, opposite signs contribute zero to the difference. For equal signs $\sigma$ the real part of the contribution of $(j,k)$ is
$$
  2\operatorname{Re}\frac{1-\lambda_j\bar\lambda_k}
                                {\sigma(\lambda_j+\bar\lambda_k)}
   =2\frac{|x_j|(1-|\lambda_k|^2)+|x_k|(1-|\lambda_j|^2)}
                      {|\lambda_j+\bar\lambda_k|^2}\ge0.
$$
This proves (5).

Combining (4) and (5), we get
$$
 \frac{2(1+\beta)^2 N_0^2}{N_0+d}-4N_0
                \ \le\ V+2M+W,\qquad N_0=(d^2+(d\bmod 2))/2 .          \tag{6}
$$
Indeed the left side before substitution is $2T^2/(N+d)-4T/(1+\beta)$, increasing for $T\ge(1+\beta)N$. After substituting this lower bound it is increasing in $N\ge d^2/2$, by $\beta\ge1-2/d$ and $d\ge9$. Use $N\ge N_0$.

For $V$, positive and negative signs give disjoint nonconstant Fourier modes. The series of the square of the Cayley quotient has coefficients $4k v_j^k$ for frequencies $\sigma_j k$, $k\ge1$. Thus by Cauchy–Schwarz within each sign with weights $e_j$, omitting zero weights (which have $v_j=0$),
$$
 V\le u\max_{\sigma=\pm1}\sum_{j:\sigma_j=\sigma}
        \frac{16|v_j|^2(1+|v_j|^2)}{e_j(1-|v_j|^2)^3}.
$$
Each summand equals
$$
 \frac{(2-e_j+2y_j^2)(e_j^2+4x_j^2 y_j^2)}
               {2 e_j |x_j|^3}
   \le \frac{(1-e_j/2)e_j}{(1-e_j)^{3/2}}
                           +\frac{2}{\sqrt{1-e_j/2}} .
$$
For the first term use that $(2-e+2z)/(1-e+z)^{3/2}$ is decreasing in $z\ge0$. For the second use $2-e+2y^2\le2$ and maximize $y^2/\sqrt{1-e+y^2}$ at $y^2=e/2$. The first coefficient of $e_j$ on the right increases with $e_j$, and the second term is at most $2+e_j$ by convexity. Using $2\max(p,q)\le d+\sqrt d+2$ yields
$$
             V\le u(d+\sqrt d+3)+\frac{u^2(1-u/2)}{(1-u)^{3/2}}.    \tag{7}
$$


## 3. An affine normalization of the determinant

Write $X=\sum_{i>1}z_i A_i$ for the tail perturbation. Regard combinations of $B$ and $A_i$ as coefficient vectors, with the seminorm and sesquilinear form inherited from $H$ under the normalization of $B$. Write $[Y,Y]$ for the squared seminorm. Thus $[B,B]=1$ and $\operatorname{spr}(Y)^2\le[Y,Y]$. Introduce a scalar variable $v$ and put
$$
  Y=-itvB+X,\qquad U_0=\operatorname{Tr}B,\qquad
  G(v,X)=\frac{d}{w^2}\left(|v|^2+[Y,Y]+
                  \frac2d\operatorname{Re}(\bar v\operatorname{Tr}Y)\right).
$$
This is a positive semidefinite form by $|\operatorname{Tr}Y|\le d\sqrt{[Y,Y]}$. Define the entire function
$$
 f(v,X)=\frac{\det(B-it I+v I+Y)}{w^d}
     \exp\left[-\frac{itU_0+d[B,Y]+ditv+\bar U_0 v+it\operatorname{Tr} Y}{w^2}\right],
$$
with the bracket linear in its second argument. Then
$$
                        |f(v,X)|^2\le e^{G(v,X)}.                    \tag{8}
$$
Indeed for the eigenvalues $\mu_j$ of $B+Y$ use
$\log(|\mu_j+v-it|^2/w^2)\le|\mu_j+v-it|^2/w^2-1$
and sum, estimating $\sum|\mu_j|^2\le d[B+Y,B+Y]$. The affine terms are exactly the ones removed by the exponential.

We need a lower bound at the origin. Put
$$
             c=c(t)=\frac1{1-u/(1+t^2/2)} .
$$
We claim
$$
  |f(0,0)|^2
      =\prod_j\frac{|\lambda_j-it|^2}{1+t^2}
                           \exp(2t y_j/(1+t^2))\ \ge\ \frac1c .      \tag{9}
$$
Here the exponential is included in each factor. For an individual eigenvalue with $e=e_j$ and $y=y_j$ its factor equals
$$
 \left(1+\frac{-e+2y^2-2ty}{1+t^2}\right)\exp(2ty/(1+t^2)).
$$
By symmetry take $t>0$, treating zero by continuity. For $|y|\le\sqrt{e/2}$ the minimum is at $y+t y^2=t e/2$ with $y\ge0$. Indeed the derivative has the sign of $2y+2t y^2-t e$, negative for negative $y$ in that interval and crossing once on the nonnegative part. Set $b=2 y/t$ at this minimum. Then $e=b+t^2 b^2/2$, $0\le b<1$, and the minimum is at least
$$
  (1-b)\left(1+\frac{t^2 b}{1+t^2}\right)
       =1-\frac{b+t^2b^2}{1+t^2}
       \ \ge\ 1-\frac{e}{1+t^2/2}.
$$
This also holds if $e=0$. Multiplying these lower bounds proves (9).

We will also use the first derivative $g_v=\partial_v\log f(0,0)$, equal to
$$
                    \operatorname{Tr} C-\frac{\bar U_0+t^2 U_0}{w^2}.
$$
It satisfies
$$
                             |g_v|^2\le3u^2 c.                       \tag{10}
$$
To see this subtract $t\operatorname{Im}\lambda_j^2/w^2$ in the $j$th scalar contribution, leaving the sum unchanged because $\operatorname{Tr}B^2$ is real. With $\lambda=x+iy$ and $e=e_j$, the resulting fraction has denominator $w^2(\lambda-it)$ and numerator
$$
              1-|\lambda|^2+t^2 e+2t y(1-x^2)-2it x y^2.
$$
The first two terms have total at most $e w^2$. For the last two terms use
$$
        (1-x^2)^2+x^2y^2=e^2+(1-3e)y^2+2y^4\le e^2+(1-2e)y^2\le\max(e^2,e/2),
                   \qquad 2y^2\le e .
$$
Their total modulus is at most $\sqrt2 e |t|$. Thus the numerator has modulus at most $(1+1/\sqrt2)e w^2$. Also $|\lambda-it|^2=1-e+2y^2-2ty+t^2\ge1-u+t^2/2\ge1/c$. Sum and square to get (10).

## 4. Pricing the two kinds of second derivative

The scalar estimate we need is sensitive to how the two directions are used. For an entire function $f$ satisfying (8), put $g=D\log f(0)$ and $\mathcal H=D^2\log f(0)$, assuming (9). Write $\mathsf e=\exp(1)$ and
$$
     b=|f(0)|/\sqrt{\mathsf e},\qquad
     L=b^{-1}-b,\quad J=2/L,\quad K=(1+b^2)/(1-b^2).
$$
We have the following pair of bounds on the symmetric complex bilinear form $\mathcal H$:
$$
 \begin{aligned}
 |\mathcal H(\xi,\zeta)|^2
   &\le (\mathsf e c-(\mathsf e c)^{-1})^2 G(\xi)G(\zeta),\\
 |\mathcal H(\xi,\zeta)|^2
   &\le (\mathsf e c-2+(\mathsf e c)^{-1})
                   (4G(\xi)+|g(\xi)|^2)G(\zeta).                    \tag{11}
 \end{aligned}
$$
In particular the second estimate only loses one power of $c$ on the main term.

Here is a proof. For $G(\xi)=1$, restrict to $\xi$ times the unit disk variable and divide $f$ by $\sqrt{\mathsf e}$, choosing an overall phase so that the value at zero is $b\in(0,1)$. The first two Taylor coefficients after the constant can be written
$$
    (1-b^2)z,\qquad
       (1-b^2)\big[(1-|z|^2)z'-b z^2\big],
                           \quad |z|,|z'|\le1.
$$
Indeed apply the disk map $(w-b)/(1-bw)$, divide by the variable using Schwarz's lemma and apply the derivative bound for a disk self-map at zero. Thus $g(\xi)=L z$ and
$$
    |\mathcal H(\xi,\xi)+K g(\xi)^2|
                  \le 2L-J|g(\xi)|^2.
$$
The uncorrected diagonal is consequently bounded by $2L+(K-J)L^2=b^{-2}-b^2$, since $K^2-J^2=1$. By homogeneity and continuity these diagonal estimates give bilinear bounds using the corresponding Hermitian forms. Indeed a symmetric complex bilinear form bounded on the diagonal by a squared norm is bounded on any pair by the product of the two norms. Apply the sum-and-difference polarization identity to norm-one arguments and use the parallelogram law. A seminorm follows by regularization, with directions in the kernel of $G$ also handled directly by boundedness of $f$ along complex lines. This proves the first bound of (11) by $b^{-2}\le\mathsf e c$.

For the second, retain the gradient correction through polarization. With $R(\xi)=2L G(\xi)-J|g(\xi)|^2\ge0$, Cauchy–Schwarz gives
$$
 \begin{aligned}
 |\mathcal H(\xi,\zeta)|^2
    &\le\left(\sqrt{R(\xi)R(\zeta)}+ K |g(\xi)g(\zeta)|\right)^2\\
    &\le \left(R(\xi)+\frac{K^2}{J}|g(\xi)|^2\right)
                          \left(R(\zeta)+J|g(\zeta)|^2\right)\\
    &=L^2(4G(\xi)+|g(\xi)|^2)G(\zeta).
 \end{aligned}
$$
Use $L^2\le\mathsf e c-2+(\mathsf e c)^{-1}$.

The exponential in $f$ removes only affine terms from the logarithm, so its second derivatives are exactly the negative mixed resolvent traces. For tail directions we have $G(0,A_i)=d H_{ii}/w^2$ in the corresponding coefficient coordinates. Hence the first bound of (11) gives
$$
    W\le \delta^2 Q(u),\qquad
    Q(u)=\mathsf e^2 J_2-2+\mathsf e^{-2} J_{-1},\qquad
                    J_j=\mathbb E c^j .                            \tag{12}
$$
We used $c^{-2}\le c^{-1}$. For $M$, use $\xi=(1,0)$ and the same tail directions as second arguments. Then $\operatorname{Tr}C X_i=-w\mathcal H(\xi,(0,A_i))$, and $G(1,0)=d+2t\operatorname{Im} U_0/w^2$. Because $c$ is even in $t$, the odd part integrates to zero. Equation (10) and the second estimate of (11) give
$$
 M\le \delta\,\mathbb E\left[(\mathsf e c-2+(\mathsf e c)^{-1})
                       (4d+3u^2 c)\right].
$$
The scalar integrals are explicit. Writing $r=\sqrt{2(1-u)}$ we have
$$
     J_1=1+\frac{2u}{r(1+r)},\qquad
     J_2=2J_1-1+\frac{2u^2(1+2r)}{r^3(1+r)^2},\qquad
     J_{-1}=1-(2-\sqrt2)u.                                        \tag{13}
$$
Indeed $c=1+2u/(t^2+r^2)$, and
$\mathbb E(t^2+r^2)^{-1}=1/[r(1+r)]$ by partial fractions. Differentiate with respect to $r$ for the next term. Thus
$$
 M \le d\delta\, P_d(u),\qquad
 P_d(u)=4(\mathsf e J_1-2+\mathsf e^{-1}J_{-1})
         +\frac{3u^2}{d}(\mathsf e J_2-2 J_1+\mathsf e^{-1}).         \tag{14}
$$

## 5. The remaining scalar inequality

Substitute (7), (12) and (14) into (6). The necessary inequality is
$$
 (2-\delta/d)^2\frac{2N_0^2}{N_0+d}-4N_0
 \ \le\
  u(d+\sqrt d+3)+\frac{u^2(1-u/2)}{(1-u)^{3/2}}
         +2d\delta P_d(u)+\delta^2 Q(u).                                      \tag{15}
$$

For $d\ge48$ this is already impossible by elementary bounds. Put $\eta=1-u$. From $s^2+\delta^2\ge d^2\gamma$ and $s>d-2$,
$$
       \delta(1-1/d)\le \eta+\frac{\delta^2}{2d-3}.
$$
Indeed $d\sqrt\gamma-s\le \delta^2/(d\sqrt\gamma+s)$ and $d\sqrt\gamma\ge d-1$. Since $\delta<2$, this gives $\delta\le1.1\eta$. By (13),
$J_1=(2+r)/(r(1+r))\le\sqrt{2/\eta}$ and $J_2\le J_1/\eta$. Using also $\eta J_1\le1$ pointwise in the integral, (2), (12) and (14) give
$$
  2d\delta P_d(u)\le 29d+26\sqrt{3d},\qquad
                 \delta^2 Q(u)\le13 .
$$
Thus after division by $d^2$ the right side of (15) is at most
$$
    \frac{30d+\sqrt d+16+(3d)^{3/2}+26\sqrt{3d}}{d^2}<1.6 ,
$$
as seen already at $d=48$. The left side divided by $d^2$ is at least $(2-2/d)^2 d/(d+2)-2>1.6$.

For $9\le d\le47$ a rational bisection suffices. We detail the check to make the proof reproducible. Start with $[0,1-1/(3d)]$ for $u$ by (2). On a cell $[\ell,h]$ use
$$
  m_0=\gamma\big[d^2+2(d\bmod2)(1-2/d)(1-h)\big],\qquad
  G_0=(d-\ell)^2,\qquad k=1+G_0/d^2.
$$
By (1) and (3) we need $G_0(1-\delta/d)^2+\delta^2\ge m_0$. Discard the cell if $G_0<m_0$. Otherwise use
$$
                   \delta\le (G_0/d-\sqrt{k m_0-G_0})/k ,
$$
the smaller root bound since the quadratic decreases on $[0,2]$ and its minimum lies below $m_0$. In fact $k m_0-G_0\ge d^2\gamma-(1-\gamma)d^2>0$.

Use this upper bound in (15), decreasing its left side and increasing its right side. Bound positive powers of $u$ using $h$, and $1-u/2$ in the numerator by $1-\ell/2$. In (12) and (14) bound $J_1,J_2$ at $h$ in positive terms by monotonicity, and take $\ell$ for $J_{-1}$ and for the negative $J_1$ term. Use $2.718<\mathsf e<2.719$ and $2-\sqrt2>0.5857$. Square roots can be rounded outwards to the next multiple of $2^{-40}$ by integer square root. If these bounds do not yet contradict (15), bisect and repeat.

The [certificate](ppt-cutoff.py) verifies the strict opposite of (15) in this way. There are 963 terminal cells over the 39 dimensions, with maximum bisection depth twelve. No matrix search, floating point inequalities or root finding over the space of states are used. This completes the proof. $\square$

The [flag argument in five](ppt-five-dimensional.md), [angular estimates in seven and eight](ppt-angle.md) and [shifted-circle proof in six](ppt-six.md) complete the remaining cases above the known results through four.

