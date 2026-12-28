# An infrared bound by varying a transverse period

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the argument, independent review and checks. Use the actual Wilson coefficients and the unit-period comparison of [Wilson quotient](Wilson-quotient.md). All estimates below hold in mesh upper limit at each fixed physical side, uniformly in the choice of that side. No comparison of the bare coefficients between two physical sides is used.

## 1. Result

Let $a$ be the mesh, $M=L/a$, and take the same Wilson coefficient as on that actual box for every auxiliary rectangular partition function. With probability Haar and with the transfer normalized by its largest eigenvalue,
$$
 \begin{split}
  0\le\limsup_{a\downarrow0}
   \frac{f(C_{\lceil r/a\rceil})-f(C_M)}{a^4}
   &\le C\frac{(1+\log r)^2}{r^2},\\
  \limsup_{a\downarrow0}\log\operatorname{Tr}T^{t/a}
   &\le C L^2\big((1+\log L)^2+L/t\big),\\
  \limsup_{a\downarrow0}\log d([0,E])
   &\le C L^2(1+\log L)^2+C\sqrt{L^3 E}
      \qquad(0\le E\le L^3).
 \end{split}                                                     \tag{1}
$$
Here $1\le r\le L$, $t\ge1$ in physical units, and $T$ in the last two lines is on the original spatial side. Thus the thermal Shannon entropy at period $L$ is $O(L^2(1+\log L)^2)$ and the mean Perron-relative energy is $O(L(1+\log L)^2)$. In particular an entropy proportional to physical spatial volume is excluded even if the heat trace is dominated by extremely small splittings on every large box.

The proof uses two different facts about changing a side. A limiting trace is a sum of pure exponentials with **integer** multiplicities at each fixed transverse shape. Also, changing a transverse side gives the same property by interchanging axes. Analytically continuing a high imaginary time at real transverse length bounds how fast each ordered exponent can move under a length change. The logarithmic losses below come from using that bound down to successively smaller transverse lengths.

## 2. Compactness with the bulk term removed

Pass to an arbitrary subsequence at fixed $L$ and then extract once more. At lengths $t,x,y,z>1$ write
$$
 F(t,x,y,z)=\lim\left[\log\mathcal Z(B)-|B| f(C_M)\right],
 \quad P(t,x,y,z)=F(t,x,y,z)/(txyz),
$$
rounding the four lengths to mesh sites, with $|B|$ the **actual rounded** number of sites. These limits exist simultaneously on the extracted sequence, locally uniformly with rounding. Lengths equal to one are allowed by taking the same compactness on the open domain of lengths $>1/2$. The needed initial uniform bound is
$$
        0\le P(r,r,r,r)\le C_0,\qquad 1/2<r\le L.
$$
For the upper bound one can use [Wilson quotient (4)](Wilson-quotient.md#2-choice-of-periods-and-prices) with a single fixed deep index $j$ and $q_j=\lfloor 1/(2a_j)\rfloor$, comparing with $n_j$ and using side monotonicity. This bound and monotonicity give an upper bound for all rectangles in this open domain, even when some lengths exceed $L$.

Here are compactness details. The exponential of the bulk-subtracted expression in any one direction at fixed other lattice sides is a sum $\sum_i e^{t\lambda_i}$ with real exponents ordered decreasingly and multiplicities, by the positive transfer. Extend in this one variable to real $t$ using the spectral formula. A bound at a slightly smaller grid time bounds the largest exponent above, and bounds all derivatives at interior times since $|\lambda|^m e^{\delta\lambda}$ is bounded on a left half-line. Thus the exponentials of the subtracted expressions are equicontinuous up to rounding on compact subsets by telescoping in the four axes. Extract their continuous limit. In any one variable, diagonal extraction of the ordered exponents in $[-\infty,C]$ gives a sum of the same kind, possibly empty. Indeed a bound at a smaller time makes the tails uniformly negligible on compact subintervals of larger times, since the $j$th exponent is at most $(C'-\log j)/t_0$ from the bound at $t_0$. If the limiting function vanishes at a real point, the whole coordinate line there vanishes. Repeating forces zero everywhere, impossible at the actual cube. Thus the logarithm gives $F$ as stated. The exponents of each line are uniquely determined by removing the successive leading terms at infinity, so the ordered exponents also converge and vary continuously in the transverse parameters, allowing $-\infty$ for absent entries. The same extraction proves local convergence of the one-variable spectral sums for complex times with real part $>1/2$. No common continuum Hilbert space for different transverse sizes is assumed.

In particular for each $t>1/2$ the mesh limit of the logarithm of the Perron-normalized trace is
$$
          F(t,x,y,z)-t\lambda_1(x,y,z).
$$
The estimates below are independent of this extraction. The function $P$ is nonincreasing in each side by pressure monotonicity.

## 3. A transverse spectral inequality

Here is the analytic fact we use. Write $w=\log(x-b)$ with $b\ge1$. Let $G(t,x)>0$ for real $t>1/2$, $x>1/2$ be a sum
$$
       G(t,x)=\sum_j e^{t\lambda_j(x)}
$$
as above, and also such a sum with the roles of $x,t$ reversed. Assume the same local boundedness and continuity as in §2 and that for every compact interval $I\subset[b,\infty)$
$$
         \log G(t,x)\le Dt+B_I,\qquad t\ge1,\quad x\in I,          \tag{2}
$$
where $D$ is independent of $I$. Then for $b<x_1\le x_2$ every finite ordered exponent at $x_2$ remains finite at $x_1$ and
$$
 Q^{-1}(D-\lambda_j(x_2))\le D-\lambda_j(x_1)\le Q(D-\lambda_j(x_2)),\qquad Q=\frac{x_2-b}{x_1-b}.       \tag{3}
$$
A level finite at either endpoint remains finite at the other. An additive shift proportional to $tx$ in $\log G$ is harmless when checking these hypotheses, with the corresponding change to the exponents and slope bound.

### 3.1. A uniform strip at large imaginary time

Put $g(t,w)=G(t,b+e^w)$. Fix a real $w_0$ and $0<\kappa<1$. For $s>1$ and $Y\to+\infty$ the functions
$$
                  g(s+iY,w_0+\zeta/Y)
$$
extend holomorphically in $\zeta$ on every compact subset of $|\operatorname{Im}\zeta|<\kappa(s-1)$ eventually. They are bounded there by $C e^{Ds}$, with $C$ independent of $s$ and of the compact subset. The starting $Y$ may depend on both. The same assertion holds at $-iY$.

For the proof fix a large constant $H$, put $w=w_0+H\cos\theta$ and consider the Fourier series of $g(t,w)$ in the real angle $\theta$. On $\operatorname{Re}t\ge1$ its sup norm on the real circle is at most $e^{B+D\operatorname{Re}t}$ by the time trace. For real $t\ge1$ it is analytic on $|\operatorname{Im}\theta|\le\rho$ with the same bound, enlarging $B$, whenever $H\sinh\rho<\pi/2$. Indeed $\operatorname{Re}(b+e^w)>b$ there, and taking absolute values in the transverse trace replaces $x$ by its real part. These real parts stay in one compact interval. Analyticity in either variable separately on the indicated sets suffices.

We detail the Fourier estimate to avoid a prefactor growing with $Y$. For any small $\delta>0$ use smooth frequency projections, one low pass supported on $|n|\le(1+\delta)N$ and subsequent blocks on $R\le |n|\le(1+\delta)R$, starting at $R=N$ and increasing geometrically. For instance telescope low passes $\chi(|n|/R)$ with $\chi=1$ up to one and zero beyond $\sqrt{1+\delta}$, ratio $\sqrt{1+\delta}$. Split high blocks into positive and negative frequencies. Each projection has bounded sup-to-sup norm independent of $R\ge1$, by summing its convolution kernel estimated by $C R\min(1,(R|\theta|)^{-2})$ on $[-\pi,\pi]$ using two discrete differences. For real $t$ a high block on the real circle therefore costs at most
$$
                 C e^{B+Dt-\rho R}.
$$
Indeed apply the projection on the appropriate shifted line and move back by $\rho$ using the maximum principle for a polynomial with least frequency at least $R$, conjugating the frequency direction if necessary. For $\operatorname{Re}t\ge1$ the bound without the last saving holds. Apply the two-constants theorem in the quadrant with vertex $1$ to each projected value times $e^{-Dt}$, which is bounded there. The harmonic measure of the real ray at $s+iY$ is $\omega=(2/\pi)\arctan((s-1)/Y)$. Thus on the real angle circle a high block costs $C e^{B+Ds-\rho R\omega}$. On a complex angle it costs an additional $e^{(1+\delta)R|\operatorname{Im}\theta|}$ by the polynomial maximum principle. The low pass has that latter bound with $R=N$ and no saving.

Choose $H,\rho,\delta$ so $(2/\pi)H\rho>(1+\delta)\kappa$, possible by taking $H$ large. With $N=Y/(s-1)$ and the inverse angle near $\pi/2$ solving $H\cos\theta=\zeta/Y$, one has $|\operatorname{Im}\theta|\le (1+o(1))\kappa(s-1)/(HY)$ uniformly on any such compact subset. Consequently the high blocks are bounded by $C e^{B+Ds-c R/N}$ for some $c>0$ and the low pass by $C'e^{B+Ds}$. Summing the geometric scales proves the claim, with locally uniform convergence. The same estimates on a small fixed complex neighborhood at bounded $Y$ follow by using a fixed low pass and a positive lower bound on $\omega$. In particular for fixed $s>1$,
$$
          |\partial_w g(s+iY,w)|\le C_s(1+|Y|)                     \tag{4}
$$
locally uniformly for real $w$, by Cauchy's inequality, using the same constants on a compact interval of centers.

### 3.2. Velocities of the individual levels

For each ordered exponent $\lambda_j(b+e^w)$ there is a finite pointwise Lipschitz constant at every point where it is finite. To see this, isolate a value $\lambda_*$ at $w_0$ in a small interval with no other distinct exponents. Its finite cluster has the same size at nearby $w$. Let $h$ be the maximal absolute displacement from $\lambda_*$ in the cluster at $w$, assuming $h>0$. Fix a nonnegative smooth compactly supported function $\psi$ vanishing at zero and equal to one at $\pm1$. The spectral sum
$$
           \sum_i e^{s\lambda_i}\psi((\lambda_i-\lambda_*)/h)
$$
is zero at the center for small $h$ and bounded below by a positive constant at $w$. By Fourier inversion and (4) its change is at most $C |w-w_0|(1+1/h)$. Hence $h\le C'|w-w_0|$ as asserted. This argument needs the integer multiplicities of the trace, since the detected exponent has weight at least $e^{s(\lambda_*-h)}$.

Thus almost everywhere all finite exponents are differentiable in $w$. One elementary justification restricts each function to countably many sets with uniform pointwise Lipschitz constant and neighborhood size, tests the defining inequalities on a countable dense subset for measurability, uses a Lipschitz extension on short pieces and takes density points there. The distance from a nearby point to the set is $o(|w-w_0|)$ at a density point, and the uniform bound from points of the set identifies the ordinary derivative. The same countable cover shows that the functions map null sets to null sets on their finite domains.

At a point of common differentiability choose $Y\to\infty$ with $e^{iY\lambda_j}\to1$ for every finite exponent there, by simultaneous recurrence on finite tori and diagonalization. For real $\zeta$ the limit of the functions in §3.1 is
$$
                \sum_j e^{s\lambda_j}e^{i\zeta\partial_w\lambda_j}.
$$
Uniform tails at real transverse arguments justify the limit, including any absent exponents. The strip bound and normal families give its analytic continuation bounded by $C e^{Ds}$. For each $0<\kappa'<\kappa$ this implies
$$
       \sum_j e^{s\lambda_j}\cosh(\kappa'(s-1)\partial_w\lambda_j)
                              \le C e^{Ds}.
$$
Indeed the even moments of the positive measure are finite and given by the signed even derivatives at zero. Apply Fatou first to the integrals of $(2\sin(hv/2)/h)^{2m}$, which are centered differences of the characteristic function, and then dominated convergence. Sum the nonnegative series of the hyperbolic cosine inside the Taylor radius, taking the average at opposite imaginary arguments. Let $s\to\infty$ for each summand, then $\kappa',\kappa\uparrow1$. This gives
$$
                       |\partial_w\lambda_j|\le D-\lambda_j .
$$
For completeness, $D-\lambda_j\ge0$ by (2). On an interval of finiteness apply the derivative bound to $\log(D-\lambda_j+\epsilon)$ for $\epsilon>0$. It has pointwise Lipschitz constants everywhere there and derivative bounded in modulus by one almost everywhere. Such a function is 1-Lipschitz. Indeed the difference from any line of slope greater than one maps its exceptional null set to a null set. If the difference increases between two points, some intermediate value outside that null image is first attained from below at a point with strictly negative derivative, a contradiction. Apply the same argument to the negative function. Sending $\epsilon\downarrow0$ proves (3) on that interval. Continuity in the extended real line and (3) prevent any finite endpoint in $w$ where the exponent disappears. This proves the spectral inequality.

## 4. The pressure estimate closes on itself

To obtain the dependence on $r$ separately, fix any $2\le R\le L$ and put
$$
                    A=1+\max_{1\le u\le R}u^2 P(u,u,u,u).
$$
It is finite by §2. For $2\le r\le R/2$ choose $x_0,y,z\in[r,2r]$. Use the spectral inequality with
$$
   G(t,x)=\exp\{ F(t,x,y,z)-(A/r^2)txyz\}.
$$
Call its decreasing exponents $\lambda_i(x)$ and let $E_i=\lambda_1(x_0)-\lambda_i(x_0)$. These are exactly the limiting physical energies on that transverse rectangle. For $t,x\ge1$ take the smallest of $r,t,x$ and use monotonicity and the definition of $A$. This gives
$$
 \log G(t,x)\le
 \begin{cases}
    0 & t,x\ge r,\\
    A yz\,t/x & x\le\min(t,r),\\
    A yz\,x/t & t\le\min(x,r).
 \end{cases}
$$
Overlapping cases are understood as separate upper bounds. In particular (2) holds for each $b\ge1$ with $D=Ayz/b$, independently of the largest $x$ to which the analytic argument is applied. Indeed for $t\ge\max(r,\sup I)$ use the first two bounds, and absorb the remaining compact region in $B_I$. At $x_0$ one has
$$
                  -C A yz/r \le\lambda_1(x_0)\le0.
$$
For the lower bound use $G(r,x_0)\le e^{r\lambda_1(x_0)/2}G(r/2,x_0)$, the upper bound just obtained at $r/2$ and $F(r,x_0,y,z)\ge0$.

Set $N=2+\lceil\log_2(2r)\rceil$. Choose any $k\in[4N,r]$. Starting at $x_0$, halve till the first $x_*\in[k,2k)$, allowing no halvings. At a step from $x$ to $x/2$ take $b=x/(4N)\ge1$. Write $v_i(x)=-x\lambda_i(x)$. By (3),
$$
       v_i(x/2)\le \frac{x-b}{x-2b}v_i(x)
                  +\frac{x}2\left(\frac{x-b}{x/2-b}-1\right)D
              \le \left(1+\frac1N\right)(v_i(x))_+
                    + C A yz N.
$$
All finite exponents persist in the same order. Iterating at most $N$ times gives an absolute $C_1$ such that
$$
               -x_*\lambda_i(x_*)\le C_1(r E_i+Ayz N^2).
$$
Since $F(1,x_*,y,z)\le C_0 x_* yz$, summation after exponentiation yields
$$
    \log\sum_i e^{-t E_i}
        \le C_2 yz\left(k+\frac{A N^2}{k}\right),
               \qquad t\ge C_1 r/k .                              \tag{5}
$$
Indeed $G(1,x_*)\ge \exp(-C_1 A yz N^2/x_*)\sum_i\exp(-C_1r E_i/x_*)$. Use $k\le x_*<2k$, the unit bound and time monotonicity. Here only $G(1,x_*)$ is used. In particular the constant multiplying $k$ on the right uses the original unit-scale estimate, independent of $A$. The constants in (5) are uniform in the original physical size, in the extraction and in all the chosen lengths. None of the potentially very large local analytic bounds $B_I$ remains.

Fix a sufficiently large absolute $K$ and take $k=K N^2$ whenever $K N^2\le r$, so (5) applies at $t=r$. At all four transverse rectangles preceding a doubling from the $r$-cube to the $2r$-cube, the one-axis defect is at most twice this log trace, by [Wilson interfaces §2](Wilson-interfaces.md#2-a-closed-test-of-transmission). Sum with weights $8,4,2,1$ and divide by $(2r)^4$. Writing $P_r=P(r,r,r,r)$, this gives
$$
       r^2(P_r-P_{2r})\le C_3\big(KN^2+A/K\big) .                 \tag{6}
$$
For bounded $r$ where that choice of $k$ is impossible one may bound $r^2P_r$ directly by a constant depending only on $K$ and $C_0$. To control the largest sizes for the maximum defining $A$, one needs the same bound **through** $R$, not just to $R/2$. First take $R=L$. For $L/2\le r\le L$ use $P_L=0$ and monotonicity to get
$$
          r^2 P_r\le 4(L/2)^2(P_{L/2}-P_L).
$$
For smaller $r$ use (6) and $r^2P_{2r}\le A/4$. Thus
$$
              A\le C_K(1+\log L)^2+(1/4+4C_3/K) A.
$$
Choose $K$ large enough to absorb the last term. For the claimed local dependence, repeat the argument for arbitrary $R\le L$ with $F$ replaced by $F-P_R txyz$, so the new pressure is $P-P_R$ and vanishes at $R$. It remains nonnegative on boxes with sides at most $R$ and satisfies the same unit-scale upper bound. This proves $r^2(P_r-P_{2r})\le C(1+\log r)^2$ whenever $2r\le L$ by taking $R=2r$. Telescope over the dyadic enlargements of $r$ until reaching $[L/2,L]$, using the already proved $L$-bound there. The sum $\sum_{j\ge0}4^{-j}(1+\log r+j\log 2)^2$ is $O((1+\log r)^2)$. This proves the first line of (1).

Finally (5) also applies on the actual transverse cube by taking $r=R=L$ and $x_0=y=z=L$. The preceding estimates only require $x_0,y,z$ to lie in $[r,2r]\cap[1,R]$. With $A=O((1+\log L)^2)$ choose
$$
         k=K'\left((1+\log L)^2+L/t\right)
$$
with $K'$ sufficiently large depending only on the constants above. If $k\le L$, (5) proves the second line of (1). Otherwise $L$ is bounded or $t$ is bounded by a fixed constant, and the unit-time bound of Wilson quotient suffices. For the last line, before passing to the upper limit, use $\log d([0,E])\le tE+\log\operatorname{Tr}T^{t/a}$ at $t=\sqrt{L^3/E}$ for $0<E\le L^3$, and send $t$ to infinity for $E=0$. The entropy bound follows from the order-$1/2$ Rényi bound at time $L/2$ as in Wilson quotient. For the mean put $W_a(t)=\log\operatorname{Tr}T^{t/a}$. Convexity gives $\mathbb E_{\pi_a}E=-W_a'(L)\le2[W_a(L/2)-W_a(L)]/L\le2W_a(L/2)/L$. All the estimates apply to every subsequential limit, which proves the mesh upper limits.

## 5. What remains

The improvement excludes order-$L^3$ residual entropy at thermal length $L$, using no quantitative mixing or phase uniqueness. It bounds the number of states below a fixed physical energy by $\exp(O(L^2(1+\log L)^2))$. The weighted bin count still admits the smaller elementary exponential upper bound $C e^{vL}$ for unit bins of negative log probability. Neither bound is polynomial. The proof uses the cost $A yz/b$ for varying one period while the other two transverse lengths stay fixed. A pressure of order $r^{-2}$ puts the displacement cost at the scale $yz/x$ that already obeys the reciprocal-length law in (3). Improving this step further requires additional structure.

## 6. An obstruction with exact traces in all four directions

The powers $r^{-2}$ in the pressure bound and $L^2$ in the thermal entropy bound in (1) cannot be improved using only the unit-scale pressure bound, coordinate permutation symmetry and positive discrete spectral traces with integer multiplicities in each axis. Even the elementary exponential upper rate of the weighted bin count can be saturated under all of these properties simultaneously.

Put $c=\pi/12$ and
$$
    h(q)= e^{c q}\prod_{n\ge1}(1+e^{-\pi(2n-1)q})^2,
        \qquad q>0.
$$
The Jacobi triple product gives $h(q)=\vartheta_3(0\mid iq)/\eta(iq)$ in the standard theta and Dedekind eta notation. The imaginary transformation of both functions gives $h(q)=h(1/q)$. Equivalently take
$\vartheta_3(0\mid iq)=\sum_{m\in\mathbb Z}e^{-\pi m^2 q}$,
$\eta(iq)=e^{-\pi q/12}\prod_{n\ge1}(1-e^{-2\pi n q})$.
The theta transformation follows by Poisson summation, and the eta transformation also follows from the identity $2\eta^3=\vartheta_2\vartheta_3\vartheta_4$ and Poisson summation of the half-shifted and alternating Gaussian sums.

With lengths $l=(t,x,y,z)$ and $V=txyz$ take
$$
                \mathcal Z(l)=\prod_{i=1}^4 h(l_i^2/V).
$$
In the time direction the four arguments can equally well be written
$$
                   t/(xyz),\quad tyz/x,\quad txz/y,\quad txy/z .
$$
Thus for every transverse rectangle this is an ordinary discrete trace with a unique largest transfer eigenvalue, integer multiplicities, and a trace-class semigroup at every positive time. The same holds in every direction by exact symmetry. The pressure is coordinatewise nonincreasing and bounded at lengths at least one. One can also sample the same formula on any mesh. The example concerns trace data, with no assertion of a local Wilson realization.

At transverse sides $L$ the Perron-normalized log trace at time $t$ is
$$
       W_L(t)=\log h(t/L^3)-ct/L^3+
                    3(\log h(t L)-ct L).
$$
At time $L$ it equals $c L^2+o(1)$ by inversion of $h$. More precisely, for every fixed real $z$,
$$
   \log\mathbb E_\pi e^{z(E-c L)}
      = W_L(L-z)-W_L(L)-z c L
      = c z^2+o(1).
$$
This follows by expanding $L^3/(L-z)$ and using $\log h(q)=cq+O(e^{-\pi q})$ at infinity. The centered energy therefore converges in distribution to a normal variable of variance $2c$. The thermal entropy is $2cL^2+o(1)$ by differentiation. The unshifted pressure on a cube of side $r$ is $4c/r^2+O(r^{-4}e^{-\pi r^2})$ for large $r$, so the difference against $L=2r$ is asymptotic to $3c/r^2$.

For fixed $E>0$ this example gives $\log d([0,E])\asymp\sqrt{EL^3}$. Count all subsets of the first $\lfloor\sqrt{EL^3/\pi}\rfloor$ distinct odd modes of the first factor, whose **total** energy is at most $E$, and for the upper bound use $W_L(\sqrt{L^3/E})$. The example leaves room to improve the fixed-energy estimate.

Fix $0<u<v$ and retain any positive thermal fraction in arbitrary bins of [Wilson bins §1](Wilson-bins.md#1-a-polynomial-upper-bound-on-any-positive-fraction-suffices). Some retained row $i$ has $|E_i-cL|\le B$ for a fixed $B$. For each fixed $0<\epsilon<v-u$, the thermal mass of $[E_i+v-\epsilon,E_i+v]$ is bounded below by a constant $c_{B,\epsilon}>0$, uniformly in such rows at large $L$, by uniform convergence of distribution functions to the continuous strictly increasing normal distribution function. This interval lies among the destinations of the bin containing $i$. Its contribution to the weighted count is at least
$$
                          c_{B,\epsilon} e^{L(v-\epsilon)}
$$
because the bin infimum is at most $E_i$. Hence even the best counts retaining any fixed fraction have lower exponential rate at least $v$. Unit bins in negative log probability give the matching upper rate by the elementary geometric sum. This identifies an obstruction to the counting implication that survives the all-axis trace constraints and the new entropy exponent. Indeed for bins $[n/L,(n+1)/L)$ a destination at energy $E$ can only receive weights with $n\ge L(E-v)-1$. Their total is at most $e^{Lv+1}/(1-e^{-1})$ times the thermal weight.

**Which condition has been lost?** For $s\to0$ the same example has $\log\mathcal Z(C_s)\sim4c/s^2$, hence two-box defect $\sim63c/s^2$. By [the four-holonomy calculation](Wilson-holonomies.md#7-all-short-periods-and-physical-times) that growth is impossible for the actual Wilson family. In particular a test retaining the same exponents across small **and** large physical scales has more information than the unit bound used in (1).

## 7. One function at every physical scale

There is a single limiting experiment that keeps both ends of the scale range. From any sequence of the actual physical sides tending to infinity, after the inner extractions of §2, extract again to obtain $F_\infty$ with the same discrete positive traces in **all** real directions of the positive length orthant, meaning each of the four coordinate lengths can take any positive value. This last extraction works simultaneously on compact sets. Write $N(r)=F_\infty(r,r,r,r)$. Then
$$
 \begin{split}
  0&\le \frac{F_\infty(l)}{\prod_i l_i}\le N(r)/r^4,\qquad r=\min_i l_i,\\
  0&\le N(r)\le C r^2(1+\log r)^2 \qquad (r\ge1),\\
  N(r)&=\tfrac d2 h(1/r)+O(1+\log h(1/r))\qquad(r\downarrow0),
 \end{split}
$$
where $d=\dim G$ and $h(u)=1+\log(1+\log\max(1,u))$. In particular the common volume term is fixed by the vanishing limiting pressure at large side. Every leading exponent is nonnegative, by $F_\infty\ge0$ and taking its time to infinity.

Indeed, for any compact set the unit estimate in §2 works with an arbitrary fixed positive lower length cutoff by choosing a finer fixed $j$. All lengths are eventually less than the anchor $L$ and hence the subtracted pressure is nonnegative. Apply the same trace compactness, then (1). For the short-distance formula subtract the common bulk before taking the limits. [Wilson holonomies (20)](Wilson-holonomies.md#7-all-short-periods-and-physical-times) gives
$$
 16N(r)-N(2r)=\tfrac{15d}{2}h(1/r)+O(1+\log h(1/r)).
$$
Iterate with weights $16^{-j-1}$ up to a fixed small side. The bounded terminal cost and the errors have the asserted bound. For the main term $h(1/r)-h(2^{-j}/r)$ lies between zero and $j\log 2$, so taking out the first value costs only $O(1)$.

**What a failure would force.** Under the [reconstruction hypotheses](Wilson-bridge-gap.md#3-removing-the-periodic-time-boundary-with-separated-fields), if the common positive spectral threshold over the supported components is zero, every such extraction satisfies
$$
                 16N(r)-N(2r)\ge 1/69,\qquad
                 N(r)\ge 1/(15\cdot 69),\qquad r>0 .             \tag{7}
$$
Indeed any strict violation of the first inequality gives a strictly smaller upper bound on compatible fine regulators by the two extractions, at integer periods with bounded physical side. [The sharper doubling theorem](Wilson-shear.md#2-the-homogeneous-four-dimensional-estimate) then gives a common positive physical gap on the same continuum hierarchy. Iteration and nonnegativity give the second inequality.

Thus any extra independent tensor factor with the positive trace property and vanishing log on short cubes, **after common bulk subtraction and with nonnegative pressure**, is trivial. Its defect tends to zero. Apply the same scalar iteration of Wilson shear on real sides to bound the defect at an arbitrary fixed side $r$ from the sides $2^{-k}r$ and send $k$ to infinity. All defects vanish. If its bulk convention makes the large-cube pressure vanish, all cube values of its log are zero, hence all rectangles by monotonicity. Without that convention, equality at every doubling makes the pressure constant by monotonicity, leaving just a bulk term.

[Finite checks](checks/check_wilson_periods.py) cover the analytic estimate's halving arithmetic, all four cuts of the modular example and its thermal tilts.
