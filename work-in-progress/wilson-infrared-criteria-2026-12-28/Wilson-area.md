# A uniform area bound for Wilson thermal entropy

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the proofs, including the parallel Astra calculation of the cylinder inequality. Work on the same funded Wilson tori as [Wilson periods](Wilson-periods.md), with the same probability Haar measure and physical units. Take the mesh limit first at fixed physical period $L$, then the chosen volume limit. For each auxiliary length use the bare coupling of that original regulator. All constants below are uniform in the original period and in compatible extractions.

## 1. The estimates

Let $F$ be any [extracted log partition function](Wilson-periods.md#2-compactness-with-the-bulk-term-removed) after subtraction of the actual cube's pressure times volume. Write $P=F/V$, where $V$ is the product of the four physical lengths. For a list $S$ of at most four lengths write $P_S$ for the pressure with the unlisted axes taken to infinity. Entries may repeat. Write $B=P_\varnothing$ and $p(t)=P_{t}-B$. These auxiliary limits are taken **inside this one extracted function**. The auxiliary lengths may exceed $L$.

**Theorem 1.** For $|S|\le2$, lengths in $S$ at least one and $1\le u\le t$,
$$
 0\le t^2(P_{S,t}-P_S)\le u^2(P_{S,u}-P_S)\le C .                \tag{1}
$$
For $1\le t\le R$ one has
$$
 \begin{split}
 0&\le F(R,R,R,R)-B R^4\le C R^2,\\
 0&\le F(t,R,R,R)-t R^3 P_t\le C t R,\\
 |W_R(t)-tR^3p(t)|&\le C t R,\qquad
 |\Psi_R(t)-tR^3p(t)|\le C R^2 .                              \tag{2}
 \end{split}
$$
Here $W_R$ is the limiting logarithm of the Perron-normalized heat trace in the time direction, and $\Psi_R$ is the [three-slab difference](Wilson-infrared.md#L14) of the same rectangles. The first two estimates do not involve Perron eigenvalues.

**On the original boxes** the following hold in mesh upper limit, for $L\ge2$,
$$
 \begin{split}
 \log\operatorname{Tr} T^{t/a}&\le C(L^2+L^3/t) \quad(t\ge1),\\
 S(\pi)&\le C L^2,\qquad \mathbb E_\pi E\le C L,\\
 \log\#\{i:E_i\le E\}&\le C L^2+C\sqrt{L^3 E}
                                      \quad(0\le E\le L^3).
 \end{split}                                                     \tag{3}
$$
These remove both powers of the logarithm from [Wilson periods (1)](Wilson-periods.md#1-result). The key step is to let **one** transverse length increase without bound in the velocity inequality. This compares two slopes with coefficient one. Taking a cube limit at the start would discard those slopes.

## 2. Fixing the bulk in two free directions

Use the simultaneous compact extraction of [Wilson periods §2](Wilson-periods.md#2-compactness-with-the-bulk-term-removed) on lengths $>1/2$, also on a slightly larger open set by its fixed lower cutoff argument. The separate positive discrete traces imply that $F$ is convex in each length. $P$ is nonincreasing in each length, with $P\le C$ when all lengths are at least $1/2$. We first prove $P\ge-C$ when all lengths are at least one, **including beyond the original side**.

With the other three lengths fixed, let $\lambda_1$ be the top exponent in the remaining length $x$. Then
$$
 F(x)\ge x\lambda_1,\qquad \lambda_1\ge 2(F(1)-F(1/2)).
$$
Use the leading term with multiplicity at least one for the first inequality and bound each term at one by its value at $1/2$ times $e^{\lambda_1/2}$ for the second. Start at $F(1,1,1,1)\ge0$. Change one length at a time from one to any value at least one. After division by volume each step preserves a uniform lower bound by the displayed inequalities and the uniform upper bound at $1/2$. Consequently all the limits defining $P_S$ are finite infima and their order is immaterial.

Fix $y,z\ge1$ and put
$$
 H(t,x)=F(t,x,y,z)-txyzP_{y,z},\qquad
 \mu(t)=t(P_{t,y,z}-P_{y,z}).
$$
Thus $\lim_{x\to\infty}H(t,x)/x=yz\mu(t)$. In the other direction $yz\mu(x)$ is the top time exponent of the trace $e^H$. The function $\mu$ is convex by passage to the limit, nonnegative, and $\mu(t)/t\to0$. Hence it is nonincreasing. In particular every top time exponent for $x\ge1$ is at most $D=yz\mu(1)$. The hypothesis (2) of [the transverse spectral inequality](Wilson-periods.md#3-a-transverse-spectral-inequality) holds with this $D$ and $b=1$. For $t\ge1$ use $H(t,x)\le H(1,x)+(t-1)D$ on each compact $x$ interval.

## 3. Comparison of the slopes

For $1\le u\le t$ and $x>1$ put $x'=1+(x-1)u/t$. Apply [Wilson periods (3)](Wilson-periods.md#3-a-transverse-spectral-inequality) to the shifted exponents at the two lengths. Every exponent finite at $x$ remains finite at $x'$, and
$$
 D-\lambda_j(x')\le(t/u)(D-\lambda_j(x)),\qquad
 t\lambda_j(x)\le u\lambda_j(x')+(t-u)D .
$$
Exponentiate, sum **with the same ranks**, and take logs. This gives
$$
 H(t,x)\le H(u,x')+(t-u)D .
$$
Divide by $xyz$ and take $x\to\infty$. The last term disappears, and the two remaining terms give
$$
                 \mu(t)\le(u/t)\mu(u).
$$
This proves (1) for two fixed lengths, first with $u=1$ for the uniform ceiling and then for any $u$. Send one or both fixed lengths to infinity to obtain all the other cases. Only the local constants in the spectral inequality were permitted to depend on the upper endpoint of the $x$ interval. They disappeared before that endpoint was sent to infinity.

## 4. Returning to four finite sides

Subtract $BV$ from $F$ and $B$ from $P$ for this section. For any $r\ge1$, telescoping the addition of the first three finite sides and using (1) gives
$$
 0\le P_{r,r,r}\le 3C/r^2,\qquad
 0\le P_{t,r,r}-p(t)\le 2C/r^2.
$$
The slope of a convex function at any finite point is bounded above by its slope at infinity. Thus each partial slope on the cube of side $r$ is at most $r^3 P_{r,r,r}$, and the three spatial slopes at $(t,r,r,r)$ are each at most $t r^2 P_{t,r,r}$. To integrate these bounds increase the sides one by one over a partition. On $[r,r+\Delta]$ use the indicated bounds with the other increasing lengths replaced in the volume factor by $r+\Delta$ and in the pressure by $r$, by monotonicity. Take the vanishing partition limit. It follows that
$$
 \begin{split}
 F(R,R,R,R)&\le F(1,1,1,1)+12C\int_1^R r\,dr,\\
 F(t,R,R,R)&\le F(t,t,t,t)+t(R^3-t^3)p(t)+6Ct(R-t).
 \end{split}
$$
Pressure monotonicity gives the lower bounds. This proves the first two lines of (2). The Perron subtraction in $W_R(t)$ in these units is $t R^3 P_{R,R,R}\in[0,3CtR]$. Also $0\le W_R(2R)\le W_R(R)=O(R^2)$. The combination for $\Psi_R$ cancels any linear subtraction. This gives the remaining estimates in (2).

Use $R=L$, (1) and decreasing $W_L$ for (3). At finite cutoff $S(\pi)\le 2W_L(L/2)-W_L(L)$ by Jensen, and $\mathbb E_\pi E\le 2[W_L(L/2)-W_L(L)]/L$ by convexity. Here $W_L$ denotes the corresponding cutoff log trace. Count levels by $tE+W_L(t)$ with $t=\sqrt{L^3/E}$ for positive $E$ in range, using $t=L$ if $E=0$. Every subsequence admits the same estimates after extraction, which proves the mesh upper limits. At the actual cube $F(L,L,L,L)=0$ before the subtraction of $BV$. Thus $-C/L^2\le B\le0$, and the pressure difference against the actual cube at side $1\le r\le L$ is at most $C/r^2$ in physical units.

## 5. Which thermal pressure is tested?

Subtract $B$ and take any further locally uniform extraction in the original period as in [Wilson periods §7](Wilson-periods.md#7-one-function-at-every-physical-scale). Write $F_\infty$ for the resulting log trace function. By (2), at each fixed $t\ge1$ the values $p(t)$ converge along it to
$$
 p_\infty(t)=\lim_{R\to\infty}\frac{F_\infty(t,R,R,R)}{tR^3}
    =\lim_{L\to\infty}\frac{\Psi_L(t)}{tL^3}
    =\lim_{L\to\infty}\frac{W_L(t)}{tL^3}.                       \tag{4}
$$
Indeed first use an arbitrary fixed $R\ge t$ with error $C/R^2$, then send $R$ to infinity. The last two limits use (2) on the original boxes of this extraction. These are positive-temperature excess pressures relative to the zero-temperature bulk. Their values may depend on the extraction. No convergence rate in $L$ for $p(t)$ at moving $t$ is asserted.

In particular $t^2 p_\infty(t)$ decreases to a nonnegative limit $c_*$. If $c_*=0$, (3) improves to $S(\pi)=o(L^2)$ and $\mathbb E_\pi E=o(L)$ along this extraction in successive upper limits. To see this, for $L\ge R\ge u$ and $j=0,1,2$, (1) gives, writing $R^j$ in a subscript for a list of $j$ entries,
$$
 0\le R^2(P_{R^j,R}-P_{R^j})
    \le u^2(P_{R^j,u}-P_{R^j})\le u^2p(u)+jC u^2/R^2 .
$$
First choose $u$ large, then $L$ sufficiently large for convergence at this **fixed** $u$. Beyond a fixed multiple of $u$ all three right sides are as small as desired. The cube slope integration gives $F(R,R,R,R)-BR^4=o(R^2)$ for $R=L,L/2$. Use monotonicity of pressure to compare $(L/2,L,L,L)$ with the smaller cube, then the preceding entropy inequalities.

The [modular example](Wilson-periods.md#6-an-obstruction-with-exact-traces-in-all-four-directions) has $c_*=\pi/12$ and entropy of order $L^2$. It tests the sharpness of (3) under the unshifted hypotheses used here. [Re-cutting](Wilson-recut.md#3-exclusion-of-the-four-factor-area-example) excludes that example for Wilson. Neither the area estimate nor $c_*=0$ gives the required exponential infrared upper bound. For instance a massless relativistic thermal pressure of order $t^{-4}$ has $c_*=0$.

## 6. A further improvement with integrable pressure

For any one such bulk-subtracted function put $p_k(r)=P_{r^k}-B$ for $1\le k\le3$, so $p_1=p$. Suppose
$$
                   \int_1^\infty r^3p_1(r)\,dr<\infty .
$$
For $r\ge2$, (1) with $u=r/2$ in each of the $k$ axes successively gives
$$
 p_k(r)\le 4^{-k}p_k(r/2)+(1-4^{-k})p_{k-1}(r/2)
 \quad (k=2,3).
$$
Indeed each replacement leaves the corresponding pressure on $k-1$ finite sides with coefficient $3/4$. It is at most $p_{k-1}(r/2)$ by monotonicity. For $k=2$ multiply by $r^4$ and iterate. The error series is summable since $s^4p_1(s)$ is bounded by a constant times the integral over $[s/2,s]$ for $s\ge2$. Hence $p_2(r)=O(r^{-4})$. For $k=3$ the coefficient after multiplication is $16/64<1$, giving $p_3(r)=O(r^{-4})$ too. The cube integral in §4 now gives
$$
               F(r,r,r,r)-Br^4=O(1+\log r).
$$
The constants depend on the integral. Such a bound on one limiting function alone gives no uniform integral bound on its approximants.
