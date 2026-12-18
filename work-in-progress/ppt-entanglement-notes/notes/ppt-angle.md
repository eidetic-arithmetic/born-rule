# The remaining angular estimates in dimensions seven and eight

Research manuscript, December 13, 2026.

**Theorem.** For $d=7,8$ the Schmidt number of a PPT state on $\mathbb C^d\otimes\mathbb C^d$ is at most $d-1$.

This continues [the explicit cutoff proof](ppt-cutoff.md). We use its notation and refer to its equations by a prefix C. Three changes matter. We retain the attenuation on the distinguished Kraus matrix when calculating the norm, charge the variance against the trace gain on the same Fourier modes, and use the vanishing of $\operatorname{Tr} B A_i$ in a separate estimate at large contour parameter.

Suppose a counterexample is given. Put
$$
  m=|p-q|,\quad N=(d^2+m^2)/2,\quad
       \alpha=\delta/d=1-\beta,\qquad
            s=\sin^2(\theta/2)=t^2/(1+t^2)
$$
so $m,s$ here replace the letters for two quantities in §1 of the companion. The preliminary bounds (C1)–(C4) still apply. The only dimension checks in deriving them are $(1-\delta/d)(d-u)^2/d>\delta$ for $0\le\delta\le2$, $d-u\ge d-2$ in the monotonicity argument, and $d\sqrt\gamma-(d-1)\ge 1/(3d)$, both true for $d\ge7$. We use (4) in [the original spectral proof](ppt-maximal.md) with the extra quadratic term retained, giving
$$
 \begin{split}
   (1-\delta/d)^2(d-u)^2+\delta^2
     &\ge\gamma(d^2+2a)+\frac{2a^2}{d(d+1)},\\
   a &\ge (1-\delta/d)\max(0,m-1+\sqrt{1-u})^2.                      \tag{1}
 \end{split}
$$
The second inequality follows by the bound on $\sum_j(1-|x_j|)$ in that preliminary argument.

## 1. The leading loss and variance

Write $r=(1-\sqrt{1-u})/(1+\sqrt{1-u})$ and
$$
              v_*=\max\left(r^2,
              \frac{1-\sqrt{1-u/2}}{1+\sqrt{1-u/2}}\right).
$$
The Cayley coordinates $v_j$ of the companion satisfy
$$
                     \sum_j\operatorname{Re} v_j\le r,\qquad
                     \max_j |v_j|^2\le v_* .                       \tag{2}
$$
Indeed $\operatorname{Re}v_j=(1-|\lambda_j|^2)/|1+\sigma_j\lambda_j|^2
\le (1-\sqrt{1-e_j})/(1+\sqrt{1-e_j})$ and the latter function is convex in $e_j$ and zero at zero. For the second bound one may maximize $(1+|\lambda_j|^2)/|x_j|$ since $|v_j|^2$ increases with this ratio. At fixed $e=e_j$ this is $(2-e+2z)/\sqrt{1-e+z}$ with $z=y_j^2\in[0,e/2]$. The derivative has the sign of $1-3e/2+z$, so the maximum is at an endpoint. Both resulting bounds on $|v_j|^2$ increase in $e$.

In the leading block of mixed traces for $wR,wRB$, restoring the $\sqrt\beta$ on the second matrix decreases the squared norm by
$$
  2\alpha|\operatorname{Tr}w^2 R^2 B|^2+
              \alpha(2-\alpha)|\operatorname{Tr}w^2 R^2 B^2|^2 .
$$
For a fixed sign $\sigma$, the two traces have Fourier coefficients at frequency $\sigma$ given respectively by
$$
          \sigma\sum_{j:\sigma_j=\sigma}(1-v_j^2),\qquad
                  \sum_{j:\sigma_j=\sigma}(1-v_j)^2 .
$$
This follows from
$$
             \frac{w}{\lambda_j-it}
                  =\sigma_j\frac{(1+v_j)e^{i\sigma_j\theta/2}}
                                       {1-v_j e^{i\sigma_j\theta}} .
$$
The sum of the two squared coefficient moduli is at least twice the squared modulus of $\sum_{j:\sigma_j=\sigma}(1-v_j)$. By Parseval and (2), the average decrease is therefore at least
$$
                   D=2\alpha(2-\alpha)[N-(d+m)r].                  \tag{3}
$$

The trace bound (C5) gives
$$
     T\ge (2-\alpha)N+\tfrac12(2-\alpha)(S-m^2)+A .
$$
When squaring this for (C4), retain the linear increments at $(2-\alpha)N$. The term $2(d^2+S)$ from the leading squared norm on the right of (C5) absorbs $2(S-m^2)$ of this gain, leaving the following amount to subtract from $V$:
$$
     b(S-m^2),\qquad b=\min\left(4,\frac{2(2-\alpha)^2 N}{N+d}-2\right)>0 .
$$
We have
$$
 V-b(S-m^2)
    \le V_*=\left(1-\frac{b(1-v_*)^3}{4(1+v_*)}\right)
           \left(u(d+m+u)+\frac{u^2(1-u/2)}{(1-u)^{3/2}}\right).     \tag{4}
$$
In fact in the variance sum in §2 of the companion the coefficient $16 k^2$ on $|\sum_{j:\sigma_j=\sigma}v_j^k|^2$ is replaced by $16 k^2-4b$, by the Fourier series for $\operatorname{Tr} C$. All weights stay nonnegative. Even using the decrease only at $k=1$, the sum for each individual $v_j$ after weighted Cauchy–Schwarz decreases by at least the fraction $b(1-v_*)^3/[4(1+v_*)]$, since $\sum_{k\ge1} k^2 z^k=z(1+z)/(1-z)^3$. The rest is the calculation for (C7) with $2\max(p,q)=d+m$.

## 2. The mixed terms and the differential on the circle

For $i>1$ write
$$
           Z_i(\theta)=\operatorname{Tr}X_i,\qquad
                   Y_i(\theta)=\operatorname{Tr} C X_i .
$$
Then $2Z_i'=iY_i$ by differentiating $X_i=wR A_i$, and
$$
      \operatorname{Tr} w R B X_i
             = \cos(\theta/2)Z_i+2\sin(\theta/2)Z_i'.
$$
Here we used $wRB=(I+it C)/w$. By integration by parts
$$
     \mathbb E|\operatorname{Tr} w R B X_i|^2
                       =\mathbb E\, s (|Z_i|^2+|Y_i|^2).
$$
Indeed the cross term in the square integrates as $\sin\theta\,\partial_\theta |Z_i|^2$, with zero boundary term. The functions are smooth through the two endpoints as one-sided limits by the rational expression for $X_i$ in sines and cosines. Therefore the actual mixed contribution to the norm after restoring $\sqrt\beta$ is
$$
              2\mathbb E (1-\alpha s)\sum_{i>1}(|Y_i|^2+|Z_i|^2).
$$
The linear trace gain from $A$ on the left of (C4) is $4(2-\alpha)N A/(N+d)$. So we need upper bounds on the integral of
$$
          2(1-\alpha s)\sum_{i>1}\big(|Y_i|^2-b_s |Z_i|^2\big),\qquad
             b_s=\frac{2(2-\alpha)N}{(N+d)(1-\alpha s)}-1.          \tag{5}
$$
In particular $b_s\ge0$. For $s\ge4/5$ we will use the lower bound $b_s\ge b_0'=4N/(N+d)-2>1$, since $(2-\alpha)/(1-\alpha s)\ge2$ there.

Let a bar over an expression in $t$ denote averaging at $t,-t$. With $c=(1-u/(1+t^2/2))^{-1}$ as in (C9), put
$$
   g_*=\frac{u^2(1+\sqrt{2s(1-s)})^2}{1-u+t^2/2}.
$$
The proof of (C10) actually bounds $|g_v|^2$ by $g_*$: retain the numerator estimate $e_j(w^2+\sqrt2|t|)$ and the denominator bound $w^2\sqrt{1-u+t^2/2}$ until after summation. For any $\ell>0$, put $y=e^\ell c$. Then
$$
 \begin{aligned}
  \overline{\sum_{i>1}|Y_i|^2}
     &\le d\delta (y+1/y-2)
                          \left(\frac4{\ell^2}+\frac{g_*}{d\ell}\right),\\
  \overline{\sum_{i,j>1}|\operatorname{Tr}X_i X_j|^2}
     &\le\delta^2\left(\frac{y-1/y}{\ell}\right)^2.                \tag{6}
 \end{aligned}
$$
To see this use the proof of (C11) on the variable disk of radius $\sqrt\ell$, dividing by $e^{\ell/2}$. The two derivatives in the Hessian each cost $\ell^{-1/2}$ on undoing the change of variable. The first derivative in that bound is multiplied by $\sqrt\ell$ before undoing it. Now use the same trace identities as in (C12)–(C14), averaging at the two signs of $t$ to cancel the odd term. Write $P(s)$ and $Q(s)$ for the minima of the first and second right sides respectively after removing $d\delta,\delta^2$, over
$$
                         \ell\in\{0.6,1,1.3,1.6,2\}.
$$


## 3. The vanishing second trace at infinity

The distinguished Takagi coordinate satisfies $\operatorname{Tr} B A_i=0$ for every $i>1$. This gives a further improvement of (5) near $\theta=\pm\pi$.

For $k\ge0$ we use the sharp bound
$$
                   |\operatorname{Tr} B^k A_i|\le d\sqrt{H_{ii}}.   \tag{7}
$$
Indeed the symmetric multilinearization of $\operatorname{Tr}Y^{k+1}$ has diagonal bound $d$ on the unit ball of the coefficient seminorm by the spectral constraint. The bound on its multilinear norm is also $d$, by the symmetric multilinear norm theorem for Hilbert spaces. Here is a proof. First use an actual Hilbert norm, adding an arbitrarily small positive definite squared norm to the squared seminorm if needed. Among tuples of unit vectors maximizing the absolute value of the form choose one maximizing the sum of squares of pairwise inner-product moduli. If a pair $a,b$ is independent, adjust phases so its inner product is real. Replace the pair by two copies of the normalized sum or two copies of the normalized difference. Both attain the original absolute maximum, since by symmetry the original value is the difference of the two new ones weighted by $\|a+b\|^2/4,\|a-b\|^2/4$ respectively, with weights adding to one. Under these same probabilities the expected contributions to the secondary sum from comparisons with all other vectors are unchanged by the parallelogram law, while the contribution from the pair strictly increases. This contradicts maximality. All arguments must thus be parallel, proving the claim. Evaluation at $k$ copies of $B$ and one $A_i$ now gives (7) by cyclicity, including after passage to the seminorm limit.

For $s\ge4/5$ write $h=1/|t|\le1/2$, and let
$$
   l=\frac{h^2}{1-h^2},\qquad
   E=h l+\frac{2h(1+h^2)}{(1-h^2)^2},\qquad
   O=h^2 l+\frac{h^2(1+h^2)(3-h^2)}{(1-h^2)^2}.
$$
Define
$$
 P_{\rm out}(s)=(1+h^2)\max_{0\le v\le1}
        \left((hv+E)^2+O^2-b_0'\max(0,v-l)^2\right).
$$
The maximum is attained at $\min(1,(lb_0'+h E)/(b_0'-h^2))$ by the two quadratic pieces. We claim
$$
            \overline{\sum_{i>1}(|Y_i|^2-b_s |Z_i|^2)}
                               \le d\delta P_{\rm out}(s).          \tag{8}
$$
In fact put $m_k=\operatorname{Tr}B^k A_i/(d\sqrt{H_{ii}})$ for fixed $i$. Terms with $H_{ii}=0$ vanish by (7) and the resolvent expansion. By (7), $|m_k|\le1$ and $m_1=0$. For $t>0$ the two components, divided by $d\sqrt{H_{ii}}\sqrt{1+h^2}$, are
$$
 \begin{aligned}
     Z_i:\quad & i\sum_{k\ge0}(-ih)^k m_k,\\
     Y_i:\quad &-h\sum_{k\ge0}(-ih)^k
                              (1+(1+h^{-2})k)m_k .
 \end{aligned}
$$
These follow by expanding $R$ and $R^2$, valid by the spectral radius bound even for nonnormal matrices. Averaging squared moduli at the two signs of $t$ removes all interactions between even and odd indices. For $Z_i$ the even part has modulus at least $\max(0,|m_0|-l)$. For $Y_i$ the even part is bounded by $h|m_0|+E$, and the odd part by $O$, by summing the geometric series and its derivative starting at $k=2,3$ respectively. Taking $v=|m_0|$ and summing over $i$ proves (8).

## 4. Rational comparison

Set $P_{\rm out}(s)=+\infty$ for $s<4/5$. Combining (C4)–(C5) with the preceding estimates gives the necessary inequality
$$
 \frac{2(2-\alpha)^2 N^2}{N+d}-4N+D
  \le V_*+\mathbb E\left[
        2\delta(d-\delta s)\min(P(s),P_{\rm out}(s))+\delta^2 Q(s)
                           \right].                                \tag{9}
$$
Indeed the leading squared norm at $\alpha=0$ is $2(d^2+S)+V$, the restoration of $\alpha$ saves at least (3), and (4) uses the linear trace gain in $S$. The rest is bounded by (5)–(8) using the linear trace gain in $A$. The notation $\alpha=0$ here refers just to omitting the attenuation factor from the mixed trace calculation.

The [rational certificate](ppt-angle.py) verifies that (9) fails throughout the range (1), (C2). We specify the interval estimates for reproducibility.

* For each possible gap $m$ start $u$ in $[0,1-1/(3d)]$. On a cell $[\lambda,\mu]$ obtain an upper bound on $\delta$ by four iterations of the smaller-root estimate in §5 of the companion. Start at two, use the previous upper bound and $\mu$ to lower-bound $a$ in (1), and use $d-\lambda$ for $d-u$ on the left. Discard impossible cells. Use the resulting upper bound for $\delta$ throughout (9). Its left side is decreasing in $\alpha$, since $N>d$ gives $(2-\alpha)N^2/(N+d)>(1-\alpha)N$. The right side increases with $\delta$ since $b$ decreases and $\delta<2<d/2$. Use $\mu$ for $r,v_*$ and all increasing factors of $V_*$, and $\lambda$ in the numerator $1-u/2$.
* For the integral use 256 equal subintervals of the angle in $[0,\pi]$, after the averaging at opposite signs. The corresponding endpoints for $s$ are $\sin^2(j\pi/512)$, enclosed by repeated half-angle identities and symmetry. On a cell enclosed by $[s_-,s_+]$ take $a=(1-s_-)/(1-s_-/2)$. Then $c\le1/(1-\mu a)$ and $g_*\le\mu^2 a(1+\sqrt{2s_+(1-s_-)})^2/(1-\mu a)$. These upper bounds suffice in (6) since $y\ge1$. Use $s_-$ in $d-\delta s$ and in the exterior estimate, the latter being nondecreasing in $h$ by its maximization formula. Average these upper bounds.
* All calculations are rational, rounding square roots and specified intermediates outward to multiples of $2^{-36}$. Exponentials at the five rational arguments are bounded above by the Taylor sum through degree 19 plus one ninth of the last term, since the remaining ratios are at most $1/10$. Bisect the $u$ cell if the bounds do not yet contradict (9).

For $d=7$ and gaps $1,3,5,7$ the certificate terminates with $81,2,1,1$ cells respectively. For $d=8$ and gaps $0,2,4,6,8$ it uses $31,5,1,1,1$. The maximum bisection depth is eight. This contradicts (9) and proves the theorem. $\square$

Together with [the flag argument for five](ppt-five-dimensional.md) and [the cutoff at nine](ppt-cutoff.md), this reduces the conjecture to dimension six. The [shifted-circle argument](ppt-six.md) resolves this last case.

