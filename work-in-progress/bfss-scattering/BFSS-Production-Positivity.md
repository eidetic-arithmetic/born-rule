# Every binary partial wave produces three particles at leading order

The [operator limit](BFSS-Production-Norm.md) gives the largest breakup probability. Its coefficient is compact, so a lower bound by a positive multiple of the identity is impossible. Here we prove strict positivity on each fixed nonzero input and a quantitative bound on the small eigenvalues.

Use the relative $1+2$ space at total size three with ordinary area on $S^8$, and let $L$ be the [spin rotation](BFSS-Supersymmetric-Scattering.md#5-untwisting-the-clifford-action-and-exchange) acting by multiplication. Write $f_\ell$ for the ordinary degree-$\ell$ projection of $L^*f$, including the spectator spin, and $\mathcal P$ for the [full leading coefficient](BFSS-Einstein-Production.md). Either real phase works.

### Theorem 1. A lower bound on the production probability

There exist $c>0$ and $\lambda_\ell>0$ such that for every incident $f$,
$$
 \boxed{\displaystyle
   \|\mathcal P f\|^2=\sum_{\ell\ge0}\lambda_\ell\|f_\ell\|^2
      \ \ge\ c\sum_{\ell\ge0}(1+\ell)^{-21}\|f_\ell\|^2 .} \tag{1}
$$
Thus the coefficient is injective and has infinite rank. For **every fixed nonzero** angular input in $L^2$ the first power of its total breakup probability is exactly 27. For unit inputs restricted to untwisted degrees $\ell\le k^{-\beta}$, $0<\beta<\nu/21$ with $\nu$ from the norm theorem, the leading probability formula has relative error $O(k^{\nu-21\beta})$ uniformly. The exponent 21 is a lower-bound estimate, with no claim of optimality.

## 1. The elastic coefficient has no missing degrees

Both $\mathcal P^*\mathcal P$ and $\mathcal K_3$ commute with the sixteen incident charges and rotations. Thus after conjugation by $L$ they are scalar on each $\mathcal Y_\ell\otimes\mathcal S$ by [the partial-wave argument](BFSS-Particle-Space.md#5-matrix-valued-two-particle-partial-waves). There is only one unordered binary label and no parity restriction. In particular the equality in (1) holds with nonnegative eigenvalues.

By [the all-size formula (1)–(3)](BFSS-All-Size-Amplitude.md#theorem-1-all-binary-splitting-coefficients-and-all-massless-pair-amplitudes) the untwisted elastic kernel at size three is a positive constant times
$$
     \frac1{1-x}+\frac{4/5}{1+(4/5)x},\qquad x=e\cdot n .
$$
Indeed $T=4(1-x)/3,\ U=(5+4x)/3$. Its coefficients on $x^m$ are $1+(-1)^m(4/5)^{m+1}\ge 1/5$. Each power is a positive operator by the tensor-power inner product, and the series converges in operator norm by domination by $2/(1-|x|)$ in the area integral and the Schur test. The elastic eigenvalue $\mu_\ell$ therefore satisfies
$$
                      \mu_\ell\ge c_0(1+\ell)^{-6}.               \tag{2}
$$
For the exponent, the kernel $(1-x)^{-1}$ has eigenvalues in ratio $(1)_\ell/(7)_\ell$ to its constant eigenvalue, with rising factorials. Indeed apply Funk–Hecke with weight $(1-x^2)^3$ and normalized Jacobi polynomial $P_\ell^{(3,3)}(x)/P_\ell^{(3,3)}(1)$. Rodrigues' formula and $\ell$ integrations by parts give the integral of $(1-x)^2(1+x)^{\ell+3}$ divided by $2^\ell { \ell+3\choose 3}$. All boundary terms vanish by the endpoint powers. The beta integral gives the ratio above.

## 2. Measuring the pair residue on a band of positive area

Use one final frame and set $p=\sqrt{1-t^2}\,e,\ r=t u$ with $e,u\in S^8$. Write $P_t$ for the integral operator in these variables from the tree representative of $\mathcal P$, with output measure $de\,du$. Its representative agrees with the physical kernel almost everywhere. The following quantitative extraction is useful since restriction of a general $L^2$ wave to $t=0$ is undefined.

Choose a smooth real function $\psi$ compactly supported in $(1/2,1)$ with
$$
      \int \psi(v)v^j\,dv=\mathbf1_{j=0},\qquad 0\le j\le6 .
$$
One can multiply a positive bump by a polynomial of degree six and invert the positive moment Gram matrix. Let $\Pi_2$ be the output projection to ordinary degree two in $u$. There is a positive constant $C$ such that for small $\delta>0$,
$$
 \left\|\Pi_2\int\psi(v)P_{\delta v}\,dv
              - c_* I_i(u)\,i\mathcal K_3\right\|_{\rm op}
                     \le C\delta^6 ,                            \tag{3}
$$
where $I_i(u)$ inserts $Y(u)$ in the near spin and $c_*\ne0$ is the scalar of [the collinear theorem (1)](BFSS-Collinear-Production.md#theorem-1-collinear-splitting-of-the-production-kernel). The output norm of this insertion integrated in $u$ equals the spectator norm by the normalization of $Y$.

We give the estimates proving (3). Use the tree diagrams with the final pair cut separated as in [Section 3 of the comparison](BFSS-Einstein-Production.md#3-choosing-the-tree-representatives-on-the-pair-cuts). Its apparent $1/t^2$ has been canceled by the quadratic insertion and its remaining denominators are spectator transfers or the constant $A=1$. All other final pair denominators stay separated from zero for sufficiently small $t$. For a mixed $D_i X_j$ term one may choose the numerator to contain the quadratic $Y_2(z)$ in $z=\sqrt2(b_j+a/2)$ as a tensor factor contracted against a polynomial. Indeed use the product of the cubic insertion with the polynomial force residue in [the mixed-pole proof](BFSS-Einstein-Production.md#2-mixed-transfers). The difference reduces to single denominators by that same prime ideal. This choice works for each ordered pair. In particular the factor divided by $X_j$ is bounded on real momenta and its derivatives of order $h$ in $z$ cost at most $C_h |z|^{-h}$.

In this frame the other spectators are $-p/2\pm\sqrt3\,r/2$. The only transfer factors which can be small are
$$
                D_i=|p-n|^2,\qquad
                X_{j,l}=\tfrac14|n-p\pm\sqrt3\,r|^2 .
$$
Consequently at $0\le t\le\delta$ the absolute kernel is bounded by a constant times one plus the sum of these three inverse squares of vector lengths. For mixed products this uses exactly the quadratic cancellation above. Put $b=|e-n|$. On $b\le C_1\delta$ each such bound integrates in either $n$ or $e$, uniformly in $u$, to $O(\delta^6)$. Indeed the sphere area in any translated ball of radius $d$ is at most $C d^8$, and the coefficient of either sphere vector in each length stays bounded away from zero. All three lengths are $O(\delta)$ there. On $b>C_1\delta$ for large fixed $C_1$ all three are comparable to $b$. The seventh $t$ derivative of the kernel is bounded by $C b^{-9}$ since each differentiation costs at most one inverse length on top of the original two powers. All other factors have bounded derivatives, including the canceled pair insertion at fixed $u$.

Define $P_0$ by taking $t=0$ in these formulas away from $b=0$. Taylor expansion on the outer region and the moments of $\psi$ leave a bound $C\delta^7 b^{-9}$ on the difference of the average and $P_0$. Its integral in either sphere variable is $O(\delta^6)$ by the eight-dimensional area estimate. On the inner cap use the two absolute bounds. Schur's test at fixed $u$ followed by integration in $u$ proves the same operator estimate. Finally $\Pi_2 P_0=c_*I_i(u)i\mathcal K_3$ by the pair residue, first on smooth inputs and then by boundedness. This proves (3).

## 3. From the band to the whole outgoing norm

Full labeled area is $t^8(1-t^2)^{7/2}\,dt\,de\,du$ in this frame. Cauchy–Schwarz on $\delta/2<t<\delta$ shows
$$
      |c_*|\|\mathcal K_3 f\|
           \le C\delta^{-9/2}\|\mathcal P f\|+C\delta^6\|f\|.
$$
Take $f$ of untwisted degree $\ell$ and choose $\delta=c_1/(1+\ell)$ with $c_1$ sufficiently small independent of $\ell$. By (2) the second term can be absorbed. We obtain
$$
            \|\mathcal P f\|\ge c_2(1+\ell)^{-9/2-6}\|f\| .
$$
Squaring gives (1). The statements about actual breakup now follow from the absolute $O(k^\nu)$ error in $k^{-27}B(k)^*B(k)$ in [the norm theorem](BFSS-Production-Norm.md#theorem-1-uniform-production-and-loss-of-elastic-probability). The result concerns the **total** norm of the three-particle output. It does not force every matrix element against a chosen output or every polarization projection to be nonzero. $\square$

[Finite checks](checks/check_bfss_production_positivity.py) cover the elastic integral ratio, moments and exponents.
