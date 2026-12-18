# The last dimension for maximal Schmidt number of PPT states

Research manuscript, December 13, 2026.

**Theorem.** Every PPT state on $\mathbb C^6\otimes\mathbb C^6$ has Schmidt number at most five.

**Consequence.** For every integer $d\ge2$, the Schmidt number of a PPT state on $\mathbb C^d\otimes\mathbb C^d$ is at most $d-1$.

The consequence is the Christandl–Müller-Hermes–Wolf conjecture. Use the known cases through four (see Lee, [arXiv:2612.11228](https://arxiv.org/abs/2612.11228)), [the flag obstruction in dimension five](ppt-five-dimensional.md), this theorem, [the angular estimates for seven and eight](ppt-angle.md) and [the cutoff proof for all larger dimensions](ppt-cutoff.md). The latter two arguments use the spectral obstruction and inertia lemma in [the first manuscript](ppt-maximal.md).

We continue with the notation of the angular estimates, citing their equations by the prefix A, and those of the cutoff proof by C. The new idea here is to estimate the angular derivative by **moving the circle into the complex plane**. The off-circle values can be controlled by a determinant gradient, with no Hessian loss. The exponential integral inequality needed to do this will be proved below.

## 1. Reduction to a balanced spectrum

Take $d=6$ throughout and suppose there is a counterexample. The preliminary estimates (C1)–(C4) and (A1) still apply. Indeed in the monotonicity argument for (C2) we have $s_1=(1-\delta/6)(6-u)>4$ at the true parameter, so for $0\le\delta'\le\delta$,
$$
        (1-\delta'/6)(6-u)^2/6 \ \ge\ s_1^2/6>2>\delta'.
$$
This proves the needed comparison with the value at zero. Also $6\sqrt{5/7}-5>1/18$. We now have $u\le17/18$ and $6-u>5$, so monotonicity on the entire interval $[0,2]$ follows from the same derivative test. The proof of (A9) is unchanged for $m=|p-q|\ge2$. The [certificate](ppt-six.py) runs the same comparison as in that manuscript and excludes $m=2,4,6$ with $4,1,1$ terminal cells, respectively.

Suppose then $p=q=3$, so $N=18$. Write $U=\operatorname{Tr}B$ and $Y=|\operatorname{Im}U|$, and put
$$
     L=1-\sqrt{1-u},\qquad r=L/(2-L),\qquad
          v_*=\max\left(r^2,\frac{1-\sqrt{1-u/2}}{1+\sqrt{1-u/2}}\right).
$$
Here $|\operatorname{Re}U|\le L$ by balance and $Y^2\le3u$ by $2y_j^2\le e_j$ and Cauchy–Schwarz. In particular $|U|<6$. We use (A1) with its lower bound on $a$ replaced by $a\ge(1-\alpha)Y^2$, where $\alpha=\delta/6$.

For a coefficient direction $X$ in the span of $I,B$ and the tail define
$$
  P(z)=\cos(z/2)B-i\sin(z/2)I,\qquad
        Z_X(z)=\operatorname{Tr} P(z)^{-1} X .
$$
At real $z=\theta$ this is the angular trace of (A5), extended to all directions. The function is antiperiodic under $z\mapsto z+2\pi$. Its energy
$$
   \mathcal E(X)=\mathbb E_\theta\big(4|Z_X'(\theta)|^2-|Z_X(\theta)|^2\big)
               =\sum_{k\ {\rm odd}}(k^2-1)|\widehat Z_X(k)|^2        \tag{1}
$$
is a positive semidefinite quadratic form, with frequencies indexed as $e^{ik\theta/2}$, $k\in\mathbb Z$ odd. In particular the frequencies $\pm1/2$ are free. By (A5) the mixed contribution, after using the linear gain in the tail traces on the left, is at most $2\sum_{i>1}\mathcal E(A_i)$, since $1-\alpha s\le1$ and $(1-\alpha s)b_s=2-3\alpha/2+\alpha s\ge1$.

Thus the same proof through (A5) gives
$$
 27(2-\alpha)^2-72+2\alpha(2-\alpha)(18-6r)
          \le V_*+W+2\sum_{i>1}\mathcal E(A_i).                      \tag{2}
$$
Here (A4) and (C7) give
$$
 V\le V_0=u(6+u)+\frac{u^2(1-u/2)}{(1-u)^{3/2}},\qquad
 V_*=\left(1-\frac{b(1-v_*)^3}{4(1+v_*)}\right)V_0,\qquad
 b=\min(4,3(2-\alpha)^2/2-2).
$$
From (C12)–(C13), with $j=\sqrt{2(1-u)}$,
$$
 \begin{aligned}
 J_1&=1+\frac{2u}{j(1+j)},\qquad
 J_2=2J_1-1+\frac{2u^2(1+2j)}{j^3(1+j)^2},\\
 W &\le \delta^2(7.39J_2-2+0.136).
 \end{aligned}                                                      \tag{3}
$$
We used $J_{-1}\le1$, $\exp(2)<7.39$ and $\exp(-2)<0.136$, for instance by the exponential series through degree twelve with the remaining tail bounded geometrically.

## 2. The determinant metric

On coefficient space extend the squared seminorm $[X,X]$ of the cutoff proof, initially defined on the $B$ and tail directions, by
$$
     \mathcal N(\lambda I + X)
        =|\lambda|^2+[X,X]+\frac{2}{6}\operatorname{Re}(\bar\lambda\operatorname{Tr}X).
$$
This is positive semidefinite because $\operatorname{spr}(X)^2\le[X,X]$. More precisely, the mean squared modulus of the eigenvalues of $\lambda I+X$ is at most $\mathcal N(\lambda I+X)$ by that same spectral bound. Hence for every direction $H$,
$$
                        |\det H|^2\le\mathcal N(H)^6 .               \tag{4}
$$
We work with formal coefficient directions throughout, so no identification of coincident matrices is needed.

Split off the plane of $I,B$ orthogonally in this metric. Its Gram matrix has least eigenvalue $1-|U|/6>0$. We have
$$
                  \mathcal E(I)+\mathcal E(B)=V.                    \tag{5}
$$
Indeed at a real angle the matrices $P^{-1},P^{-1}B$ mix unitarily into $I,C$ as in (C5), and $2Z_X'=i\operatorname{Tr}(C P^{-1}X)$. The sum of the two integrands is therefore $|\operatorname{Tr} C^2|^2-6^2$, of mean $V$. It follows that $\mathcal E$ on the plane is at most $V_0/(1-|U|/6)$ times $\mathcal N$, using positivity and the trace of the form in the $I,B$ coordinates.

Let $K$ be an upper bound on $\mathcal E(X)$ for $\mathcal N(X)=1$ and $X$ orthogonal to this plane. Then
$$
 \sum_{i>1}\mathcal E(A_i)
       \le \alpha\left(\frac{V_0}{1-\sqrt{L^2+Y^2}/6}+K\right).       \tag{6}
$$
In fact the triangle inequality for $\sqrt{\mathcal E}$ applied to the two components, followed by Cauchy–Schwarz, adds their bounds on squared norms. Null directions of $\mathcal N$ have zero energy, since (4) makes $\det(P(z)+\lambda X)$ constant in $\lambda$ for such $X$, and its logarithmic derivative at zero gives $Z_X$ wherever $P$ is invertible. Use $\sum_{i>1}\mathcal N(A_i)=\sum_{i>1}H_{ii}<\alpha$.

In the rest of the proof $X$ is orthogonal to $I,B$ with $\mathcal N(X)=1$. Put $D_z=\mathcal N(P(z))$. Then $\mathcal N(P(z)+\lambda X)=D_z+|\lambda|^2$. For $P(z)$ invertible, $D_z>0$. Apply (4) to the one-variable determinant and estimate its derivative at zero on the circle $|\lambda|^2=D_z/5$ by Cauchy's inequality. This gives
$$
                  |Z_X(z)|^2
                  \le \frac{6^6}{5^5}\frac{D_z^5}{|\det P(z)|^2}.  \tag{7}
$$

At real angles a sharper estimate is useful. Write $\eta=u/(1+t^2/2)$ with $t=\tan(\theta/2)$. By (C9),
$$
  \frac{D_\theta^6}{|\det P(\theta)|^2}
      \le \frac{1}{1-\eta},\qquad
                 D_\theta=1-\frac{\sin\theta}{6}\operatorname{Im}U .
$$
We used $D_\theta^6\le\exp(-\sin\theta\operatorname{Im}U)$. For every $R>0$, apply the disk Schwarz derivative estimate at zero to the determinant on $|\lambda|^2<R D_\theta$, normalized by $[D_\theta(1+R)]^3$. With $w=(1+R)^6/(1-\eta)$ this yields
$$
               |Z_X(\theta)|^2\le\frac{w-2+1/w}{R D_\theta}.
$$
Indeed the inverse squared central value is at most $w$, and $w-2+1/w$ increases for $w\ge1$. Choose $R=\eta/6$, taking the limit if $\eta=0$. Since $(1+R)^6\le \exp(\eta)$ and
$$
      2\sinh(\eta/2)+\eta e^{-\eta/2}\le2\eta,
$$
the last bound is at most $24\eta/((1-\eta)D_\theta)$. The displayed inequality follows from $2\sinh(\eta/2)\le\eta\cosh(\eta/2)$ and $\cosh x+e^{-x}\le2$ for $0\le x\le1/2$, by expanding in $e^x\in[1,3]$. Consequently
$$
                \mathbb E_\theta |Z_X(\theta)|^2
                    \le G=\frac{24(J_1-1)}{1-Y/6}.                  \tag{8}
$$
## 3. Two complex translates of the circle

We first recall a form of the Lebedev–Milin exponential inequality. For an analytic function $F(z)=\sum_{n\ge1}a_n z^n$ on a neighborhood of the closed disk,
$$
   \mathbb E_\theta\exp(2\operatorname{Re}F(e^{i\theta}))
                   \le \exp\left(\sum_{n\ge1} n |a_n|^2\right).      \tag{9}
$$
To see it expand $\exp F$. In its coefficient of degree $m$ use Cauchy–Schwarz with weights $\prod_n 1/(n^{j_n}j_n!)$ on the partitions $\sum n j_n=m$. Their sum is one by the series of $\exp(\sum z^n/n)=(1-z)^{-1}$. The squared coefficient is thus at most the sum over those partitions of $\prod_n (n|a_n|^2)^{j_n}/j_n!$. Now sum over $m$ by Parseval.

Choose $T=e^h>1$ with $T^2 v_*<1$, and set
$$
      c=\cosh h,\qquad b_h=\sinh h,\qquad f=\frac5{6c}.
$$
For each $s\in\{T,T^{-1}\}$ define
$$
 \begin{aligned}
   q_s&=s^2 v_*,\\
   I_s&=\tfrac12\Big[(c-f)Y+\sqrt{u/2}\big(s r(2+r)+b_h L\big)\Big],\\
   D_s'&=(s r)^2+I_s^2+\frac{q_s^2}{2(1-q_s)}
                                  +{\bf1}_{s=T} f b_h L .
 \end{aligned}
$$
The estimate we need is
$$
   \tfrac12\sum_{\epsilon=\pm1}\mathbb E_\theta |Z_X(\theta+i\epsilon h)|^2
     \le E_T=\frac{6^6}{5^5}c^5(1+r)^2
                              \frac{\exp(D_T')+\exp(D_{1/T}')}{2}.   \tag{10}
$$

**Proof.** For $z=\theta+i\epsilon h$,
$$
     D_z=c+\frac{\epsilon b_h\operatorname{Re}U-\sin\theta\operatorname{Im}U}{6}.
$$
Put $\tau_j=-\epsilon\sigma_j$, $s_j=T^{\tau_j}$ and
$w_j=\operatorname{Re}v_j+i\sigma_j\operatorname{Im}v_j$ for the Cayley variables $v_j=(1-\sigma_j\lambda_j)/(1+\sigma_j\lambda_j)$. The eigenvalue of $P(z)$ is
$$
      \sigma_j e^{-i\sigma_j z/2}
                           \frac{1-v_j e^{i\sigma_j z}}{1+v_j}.
$$
Thus $P(z)$ is invertible throughout the closed strip $|\operatorname{Im}z|\le h$ by (A2). The exponential factors cancel in the determinant by balance. We obtain
$$
    |\det P(z)|^{-2}
       =\prod_j\frac{|1+v_j|^2}{|1-s_jw_j e^{i\theta}|^2}.
$$
Suppose $u>0$. For $e_j>0$ put
$$
\begin{aligned}
 H_j(\theta)={}&(c-f)\operatorname{Im}U\,\sin\theta\\
  &+\frac{u}{e_j}\Big[
       \log |1+v_j|^2+\tau_j f b_h(1-|x_j|)
        -2\log |1-s_j w_j e^{i\theta}|
        -(c+\tau_j b_h |x_j|)y_j\sin\theta\Big].
\end{aligned}                                                       \tag{11}
$$
The dependence on $\epsilon$ is understood. Then
$$
 \log\frac{D_z^5}{c^5|\det P(z)|^2}\le
                            \sum_{j:e_j>0}\frac{e_j}{u}H_j(\theta).
$$
Indeed bound $5\log(D_z/c)$ by $5(D_z/c-1)$. The constant part uses $\sum_j\tau_j(1-|x_j|)=\epsilon\operatorname{Re}U$ by balance. The sine term uses
$$
       \sum_j \tau_j |x_j| y_j=-\epsilon\sum_j x_j y_j=0
$$
because $\operatorname{Tr}B^2$ is real. Indices with $e_j=0$ have $v_j=0$, $|x_j|=1$ and $y_j=0$. By convexity of the exponential it suffices to estimate the angular mean of $\exp(H_j)$ for each $j$ and then take the weighted average. In (11) the subtraction of the sine term removes the first-order effect of imaginary eigenvalue displacements before this use of convexity.

Fix $j$ and abbreviate $s=s_j$. We record the following bounds:
$$
 \begin{aligned}
   (u/e_j)(1-|x_j|)&\le L,&
   (u/e_j)\operatorname{Re}v_j&\le r,&
   (u/e_j)|v_j|^2&\le v_*,\\
   (u/e_j)\log |1+v_j|^2&\le 2\log(1+r),&
   (u/e_j)(|1+v_j|^2-1)&\le r(2+r).
 \end{aligned}                                                       \tag{12}
$$
For the first three use the scalar bounds of §1 of the angular estimates at $e_j$ and convexity of their right sides as functions of $e_j$, vanishing at zero. In detail $1-\sqrt{1-e}$ and $r(e)=(1-\sqrt{1-e})/(1+\sqrt{1-e})$ are convex increasing, as is $\max(r(e)^2,r(e/2))$. For the last two bounds use $1\le |1+v_j|\le2/(1+|x_j|)\le1+r(e_j)$ and the convexity of $\log(1+r(e))=\log 2-\log(1+\sqrt{1-e})$ and $(1+r(e))^2-1$.

The constant term of $H_j$ is at most $2\log(1+r)+{\bf1}_{s=T} f b_h L$. Write the remaining terms as $2\operatorname{Re}F(e^{i\theta})$ with $F$ as in (9). For the first coefficient the real part is $(u/e_j)s\operatorname{Re}v_j\in[0,s r]$. Twice its imaginary part equals
$$
    -(c-f)\operatorname{Im}U
        +\frac{u}{e_j}\big[-s(|1+v_j|^2-1)-\tau_j b_h(1-|x_j|)\big]y_j .
$$
Indeed $\operatorname{Im}w_j=-|1+v_j|^2 y_j/2$ and $s=c+\tau_j b_h$. Hence $|\operatorname{Im} a_1|\le I_s$ by (12) and $|y_j|\le\sqrt{u/2}$. The remaining coefficients are $a_n=(u/e_j)(s w_j)^n/n$ for $n\ge2$, giving
$$
   \sum_{n\ge2} n|a_n|^2
                  \le\sum_{n\ge2} q_s^n/n\le q_s^2/[2(1-q_s)] .
$$
Here the square of the prefactor $u/e_j$ is absorbed by two powers of $|v_j|^2$ in (12). This proves $\mathbb E_\theta\exp(H_j)\le(1+r)^2\exp(D_s')$ by (9). For each $j$ the two choices of $\epsilon$ give the two values of $s$ once each. Now use (7) to conclude (10). When $u=0$ the eigenvalues are three copies of each of $1,-1$, $|\det P(z)|=1$ and $D_z=c$, so (10) is immediate. $\square$

## 4. The angular energy and the comparison

For $T\ge7/5$ still satisfying $T^2v_*<1$, write $c_k=(T^k+T^{-k})/2$ and let
$$
     a_1'=\frac{16}{c_5-c_3},\qquad
     a_0'=\max(0,8-a_1' c_3),\qquad
     a_2'=\max(8/c_3,24/c_5,48/c_7).
$$
We may take in (6)
$$
                 K=\min(a_0' G+a_1' E_T,\ a_2' E_T).                \tag{13}
$$
In fact the left side of (10) is $\sum_{k\ {\rm odd}} c_k|\widehat Z_X(k)|^2$ by Fourier expansion in the strip. For every odd $k$ we have
$$
                 k^2-1\le a_0'+a_1'c_k,\qquad
                 k^2-1\le a_2'c_k .
$$
For the first, $x\mapsto\cosh(h\sqrt{x})$ is convex increasing by its power series. Use the line through $x=9,25$ outside that interval, and the nonnegative intercept in the bound for $k=\pm1$. For the second, when $k\ge7$ the ratio $c_{k+2}/c_k\ge T^2/(1+T^{-14})>5/3$, while $((k+2)^2-1)/(k^2-1)\le5/3$. This suffices by symmetry. Now apply (1), (8) and (10).

The inequalities (2), (3), (6), (13) contradict each other on the full allowed range. Here are details of the [rational certificate](ppt-six.py). Begin with $u\in[0,17/18]$ and $Y\in[0,7/4]$, discarding cells where $Y^2\le3u$ is impossible. For $u\in[\ell,\mu]$, $Y\in[y_-,y_+]$ obtain an upper bound on $\delta$ by four iterations of the smaller-root estimate from (A1), starting at two. At each step use the current upper bound $\delta_0$ to put
$$
  a_0=(1-\delta_0/6)y_-^2,\qquad
  F_0=\tfrac57(36+2a_0)+a_0^2/21,\qquad
  g=(6-\ell)^2,\quad k=1+g/36 .
$$
Discard if $g<F_0$; otherwise take the smaller of the current bound and $(g/6-\sqrt{kF_0-g})/k$. This is valid by the monotonicity in §1, or directly by the smaller root of $g(1-\delta/6)^2+\delta^2=F_0$. The discriminant factor $kF_0-g$ is positive since $g\le36$ and $F_0\ge180/7$.

Use the resulting upper bound for $\alpha,\delta$. The left side of (2) decreases in $\alpha$ and in $r$. The right side after substitution increases with $\delta$, since the coefficient $b$ in $V_*$ decreases. Use $\mu,y_+$ for all increasing bounds in $u,Y$, except use $1-\ell/2$ in the numerator of $V_0$. In $J_1,J_2$ use a lower bound on $j$, since $(1+2j)/(1+j)^2$ decreases for $j\ge0$. For $T$ try the values
$$
    (48,42,38,35,54,60,70,80,32,30,28)/20
$$
one at a time, skipping if the upper bound on $T^2v_*$ is at least one or either upper bound on $D_s'$ exceeds four. A single successful strict comparison suffices on a cell.

All arithmetic is rational, with square roots and specified intermediate bounds rounded outward to multiples of $2^{-36}$ as in the angular estimates. For $0\le x\le4$ upper-bound $\exp x$ by its Taylor sum through degree twenty plus one quarter of its last term, since each subsequent ratio is at most $1/5$. If no comparison succeeds bisect the $u$ interval if ten times its width is at least the width of the $Y$ interval, and bisect the latter otherwise.

This gives 90 terminal cells of maximum depth eleven in the balanced case. Hence (2) is impossible as claimed. This completes the proof. $\square$
