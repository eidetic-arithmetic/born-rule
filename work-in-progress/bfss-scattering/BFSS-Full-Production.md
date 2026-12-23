# The physical five-particle amplitude as an angular distribution

The later [uniform production theorem](BFSS-Production-Norm.md) and [unrestricted Einstein comparison](BFSS-Einstein-Production.md) extend the calculation below to the leading operator on all angular packets.

Work with the relative, undeformed size-three model, energy $k^2/2$, and all spin polarizations in the [full labeled convention](BFSS-Production.md#1-result). Use the zero states and exact charge square of [OpenAI, Theorem 1.1 and Proposition 2.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). Write $B(k)$ for the scattering block from $1+2$ to $1+1+1$. A distributional amplitude specifies the result on every smooth pair of angular packets, including packets nonzero at coinciding velocities.

### Theorem 1. First amplitude without angular exclusions

There is a nonzero distribution $\mathcal P$ on the product of the two energy spheres such that
$$
             \boxed{\displaystyle
      \langle g,B(k) f\rangle
           =k^{27/2}\mathcal P(g,f)+o(k^{27/2}) .}
 \tag{1}
$$
Use arbitrary smooth binary $f$ and smooth exchange-invariant triple $g$. The remainder divided by $k^{27/2}$ tends to zero uniformly on bounded sets of smooth tests, with the usual almost-everywhere energy convention. The formula below for $\mathcal P$ uses convergent integrals, Taylor coefficients and **zero-energy** internal equations. There is no positive-energy scattering solution among its inputs. It is not a claim of angular operator-norm convergence or a pointwise value at the singular loci.

## 1. Formula

First take $f$ supported in ordinary harmonic degrees at least four, with **no** restriction on $g$. Section 5 gives a finite prescription for every other input. Fix one real unit label and use
$$
 A=I_6^{(3)}\Gamma_{3,k}^*,\quad G=QA-kA d_3,\quad
 C=E+D,\quad F=QC-k C d .
$$
Here $E$ includes the binary extension in [the separated incident wave](BFSS-Nested-Wave.md), $D$ denotes just the cut sum of the direct and crossed corrections of [the matched construction](BFSS-Matched-Breakup.md#4-a-single-physical-test), and $J$ is the [outgoing correction](BFSS-Outgoing-Pair.md#theorem-1-a-comparison-without-pair-moment-conditions). Use the same comparison choices throughout. Define a sum of two spin pairings
$$
       [U,V]=\langle Ug,Vdf\rangle+\langle U d_3g,Vf\rangle ,
$$
with inner product linear on the right. A subscript on this pairing below can restrict its position integral. The answer is
$$
         \boxed{\mathcal P(g,f)=-2\pi i\,
             (P_{\rm far}+P_{\rm near}+P_{\rm corr}+P_{\rm state}) .}
 \tag{2}
$$

Here are the four terms. All scalar weights in the instructions for a pairing are inserted once. In the singleton chart use a smooth partition homogeneous of degree zero into comparable distances and near regions $|y_i|<\sigma |c_i|$, one per pair. Each near cutoff equals one at sufficiently small ratio, is a function of that ratio, and has disjoint support from the others. Take $\sigma$ small enough to use the nested estimates. On the free triple space set
$$
       G_\infty=\Big(\sum_{i<j}B_{v,ij}\Big)\Gamma_{3,1}^*,
   \qquad E_\infty f=3^{-1/2}\sum_i
               (\Gamma_{2,1}^* f)(c_i)\widehat\otimes\tau(y_i).
$$
The $B_{v,ij}$ are the [single-denominator charge corrections](BFSS-First-Nonlinear-Force.md#3-computing-the-lower-charge-from-a-transfer-numerator), and $\tau$ includes the full labeled strength and phase. Put
$$
                P_{\rm far}=[G_\infty,E_\infty]_{\rm comparable}.
$$

For the near terms choose a smooth bump $\chi$ on $(1/2,2)$ of integral one against $du/u$. Use $W>0$ continuous. In the near parts of the singleton chart insert $\chi(|y_i|/W)$ and sum. Define the following integrands at $\rho>0$:
$$
\begin{split}
 H_W(\rho)&= W^{10} k^{-7/2}\,k [G,E]_{\rm near,\chi_W},
                     \qquad k=\rho/W,\\
 H_\infty(\rho)&=\rho^{10}[G_\infty,E_\infty]_{\rm near,\chi_\rho},\\
 K_W(\rho)&= W^{10} k^{-7/2}\, k [G,D]_{\chi_W},
                     \qquad k=\rho/W .
\end{split}
 \tag{3}
$$
In $K_W$ use the **binary** chart, insert $\chi(\langle Y\rangle/W)$ and take the entire support of $D$, with the chart multiplicity of the matched construction. In particular the singleton partition is not applied to $K_W$. These definitions involve only finite differential expressions on known free waves. In obtaining their coefficients rescale the spectator variable to $x=kc$ and expand at fixed $x\ne0,W$, then integrate in $x$. Write $[j]$ for the coefficient of $\rho^j$ in this operation, allowing half steps, and $h_j=[j]H_\infty$. Set
$$
\begin{split}
 P_{\rm near}={}&
 \int_0^\infty \left(H_\infty(\rho)
       -\sum_{j<10}h_j\rho^j\right)\rho^{-10}\frac{d\rho}{\rho}\\
 &+\int_0^\infty [10]\left(H_W-\mathbf1_{W\ge1} H_\infty\right)
                                                 \frac{dW}{W},\\
 P_{\rm corr}={}&\int_0^\infty [10]K_W\,\frac{dW}{W}.
\end{split}
 \tag{4}
$$
Indices start at zero. Subtraction in the first integral extends over the whole positive axis. The coefficient at ten in $H_\infty$ is zero.

For the last term put $c=x/k$ in the binary chart with the flat unitary density and the outer scaled oscillator. Write $J_0$ for (4) of [the outgoing calculation](BFSS-Outgoing-Pair.md#1-expansion-and-inverse) multiplied by $L^0$ and integrated as in (1) there at spectator $x$ with $k^8$ omitted. Define $F_{10}$ by retaining the coefficient of $k^{10}$ in $k^{-7/2}F$ at fixed $x,Y,t$. This means taking the charge defect of the explicit matched wave, including its separated part, using the Taylor rule of [the nested expansion](BFSS-Nested-Wave.md#proposition-1-nested-expansion) one half step farther for the defect. No solve at weight ten is involved. Then
$$
                        P_{\rm state}=[J_0,F_{10}]
 \tag{5}
$$
in $dx\,dY\,dt$ with the same local normalization. Equations (2)–(5) provide a prescription even for the low internal moments, where the two-transfer expression alone does not supply the answer.

## 2. Lower powers cancel before coefficient extraction

By [outgoing reduction (7)](BFSS-Outgoing-Pair.md#corollary-2-reduction-to-direct-pairings) the required expression before multiplication by $-2\pi i$ is
$$
            k[G,C]+k[J,F]+O(k^{14}).
 \tag{6}
$$
We first prove
$$
      k[G,C]=k[A,F]=O_\epsilon(k^{27/2-2\epsilon}),
 \qquad
      k^{-27/2}k[J,F]\longrightarrow P_{\rm state}.
 \tag{7}
$$
The first equality follows by moving the charge and using $d_3^2=d^2=1/2$. At fixed $k$, in the binary regions $A$ has shell norm at most $C_k R^{-4}W^{9/2}$ by sphere stationary phase. The bound for $C$ there is $C_k R^{1/2} W^{-9/2}$: for the unexpanded separated part use the ball estimate, and for each correction use $R^{l-j}W^{j-13.5+2\epsilon}$, with $l\le j$ and $l\le7$, hence at most $W^{-9/2}$ by trading inverse powers of $R$ for inverse powers of $W$. At comparable distances the separated factors give $O_k(R^{1/2})$ and $O_k(R^{1/2-9/2})$ respectively. Thus a radial cutoff derivative gives zero in the limit. On the overlap one may compare the near radii by [the slice change](BFSS-Nested-Wave.md#2-passage-between-slices).

Use the [strengthened matching estimates](BFSS-Deep-Overlap.md) in the proof of (6) of the matched calculation. The crossed slow coefficient at nine has the improved norm by Lemma 2 there. Its two fast coefficients then satisfy the same fast induction since the crossed separated source also obeys the nested defect bound. Put $s=kR$ and $a(s)=s^{15/2}$ below one, $s^{17/2}$ above. On each binary shell
$$
        \|F\|_{R,W}\le C k^{-1} R^{-10}a(s) W^{-9/2+2\epsilon}.
$$
This includes both input tests in the brackets. On the same shell $A$ costs $C k^8 R^{9/2}W^{9/2}(1+s)^{-17/2}$ by the separated lift, the sphere estimate and bounded physical derivatives for $k\le1$. Thus after extracting $k^{27/2}$ the product with the outside $k$ costs
$$
        C s^{-11/2} a(s)(1+s)^{-17/2} W^{2\epsilon}.
$$
At comparable distances the same estimate holds with $W\asymp R$. Summation gives (7). Replacing $A$ by $J$ replaces $W^{9/2}$ in the wave bound by $W^{-9/2+3\eta}(1+s)^2$ by [the outgoing construction](BFSS-Outgoing-Pair.md#3-physical-remainder). Both shell sums now converge uniformly with vanishing tails in $s$ and $W$. At fixed scaled spectator annulus and bounded internal coordinates the limits in (5) follow by ordinary Taylor expansion, since all defect orders below ten vanish. The powers are $k^{8+7/2+10+1-9}=k^{27/2}$. This proves (7).

## 3. Convergence of the coefficient formula

Here we give the details that permit taking finite parts in (4). In the comparable region scale both Jacobi vectors by $k$. On compact positive scaled annuli the separated source contracts against the leading singleton section to $G_\infty$ after removing $k^{8+10}$, by [the charge projection calculation](BFSS-Production.md#3-the-coefficient-in-position-space). The incident factor is $k^{7/2+9}$. The scaled volume and outside $k$ give exactly $k^{27/2}$. At small scaled radius $s$ the shell bound after this division is $C s^{18-10-9+3}$ by the three surviving incoming Taylor degrees. Each scaled derivative has its corresponding factor of radius in the estimate. At infinity use the $s^{-17/2}$ outgoing decay and allow four derivatives at cost $(1+s)^4$ there. On the incident factor the three positive lift derivative orders can be estimated without this loss since the coefficients in physical units are bounded and the physical derivatives of the incoming extension are bounded after removing $k^{7/2}$. The bound is then $C s^{18-10-9+4-17/2}$. Both ends are summable. This proves the comparable limit.

For the other regions put $L_W=H_W-\mathbf1_{W\ge1} H_\infty$. The estimates needed, for $W$ above a fixed positive lower bound, are
$$
\begin{array}{ll}
 |[j]L_W|+|[j]K_W|\le C W^{-1},&0\le j\le10,\\
 |L_W-\sum_{j\le10}\rho^j[j]L_W|
 +|K_W-\sum_{j\le10}\rho^j[j]K_W|
                  \le C W^{-1}\rho^{21/2},&0<\rho\le1,\\
 |L_W(\rho)|+|K_W(\rho)|\le C W^{-1}\rho^{10},
                                   &\rho\ge1,\quad k=\rho/W\le1 .
\end{array}
 \tag{8}
$$
Both terms vanish below some positive $W$. For $H_\infty$ the same small-$\rho$ estimates apply without $W^{-1}$ and at infinity $O(\rho^7)$ suffices.

To check (8) first use the singleton coordinates in $H_W$. Put $y=W y_0$, $x=kc$, $s=|x|$. The relative distance ratio is $\rho/s$ up to the bounded near shape. The two free waves in these variables have arguments $(x,\rho y_0)$ and either $x$ or $-x/2+O(\rho)$, respectively. The incident tail at the near axis has power $W^{-9}$, exactly offset by the near volume. The other tails have the same bound with the smooth extra factor of order $(\rho/s)^9$. The spectator volume cancels $k^9$ from the outside powers after the normalization in (3). In units of $W$, the defect starts at weight ten, offset by $W^{10}$, and the wave starts at zero. Their leading contraction is precisely $H_\infty$ since the scaled factors in its definition undo these same changes of variables. Every later index gains $W^{-3/2}$ and the separated normal cutoff tails gain arbitrary powers. These gains persist through any fixed Taylor order in $\sqrt{\rho/s}$ by [regularity of the divided coefficients and charge remainders](BFSS-Nested-Wave.md#1-regularity-of-the-divided-coefficients). In particular one may expand the physical charge through one additional index before using its bounded Taylor remainder. Each derivative on a wave contributes $\rho$ in near units, and each derivative on a tail costs a bounded shape factor. There are at most seven wave derivatives in the product.

For $K_W$ use the same $x$ in the binary coordinates and the unitary densities on both factors. At fixed $c$ the outgoing defect costs $W^{-11/2}$ after stripping $k^8$ and allowing four factors of $1+\rho$. The incoming correction costs $W^{-13.5+2\epsilon}$ after stripping $k^{7/2}$ and allowing seven such factors. Indeed an order $l$ monomial from index $j$ uses $(\rho/s)^{j-l}\rho^l$ in these units. Their product times $W^{10}$ saves $W^{-9+2\epsilon}$. This holds with scaled shape derivatives of the separated factor and its density by [the two-slice estimates](BFSS-Nested-Wave.md#2-passage-between-slices). The internal coefficients of the correction are kept fixed during this expansion, so no differentiation of a growing internal solution in the scale $W$ is needed. Bounded radial cutoffs have the same estimates since they are constant for large $R$ and smooth in the inverse radius. Normal cutoff derivatives in the ratio variable cost only oscillator polynomials on the overlap. Terms outside the separated support pair to zero.

For both calculations the near support has $s\ge c_0\rho$ with $c_0>0$. Along the small-ratio Taylor segment the spectator arguments have lengths comparable to $s$. In the binary chart this follows from the small openings and estimate (1) of the slice change. Expanding in $\sqrt{\rho/s}$ through degree twenty, including the plane wave arguments, costs at most $s^{-j}$ for a coefficient of $\rho^j$ at $s\le1$, with the additional gain $s^3$ from the incoming Taylor zero. More explicitly, the normalized arguments are $s$ times smooth functions of the ratio parameter with polynomial oscillator derivative bounds. Each derivative on a scaled wave has a factor $s$, and each existing wave derivative is accompanied by its own factor $\rho=s(\rho/s)$. Thus the gain holds also for differentiated Taylor errors. The spectator volume on dyadic shells gives the power $9+3-j$, still positive at $j=21/2$. For $s<c_0\rho$ the integrated Taylor terms omitted there cost $O(\rho^{12})$ by the same powers. At $s\ge1$ and $\rho\le1$, each nonconstant argument shift is $O(\rho)$ with the corresponding smooth ratio factor: near arguments are linear in $\rho$ times a smooth function of $\sqrt{\rho/s}$ and spectator shifts have the same property by the slice formula. Taylor expand in the shift first and then in that parameter. This avoids any loss of $s$ from differentiation, since the corresponding arguments at ratio zero are fixed. Sphere decay with any fixed derivatives gives the summable power $s^{9-17/2-4}=s^{-7/2}$. All expansions are in integrable oscillator norms as in the nested estimates. This proves the small-$\rho$ assertions.

At $\rho\ge1$ the unexpanded wave derivatives cost at most $(1+\rho)^{11}$ for $K_W$ and $(1+\rho)^7$ for $L_W$ or $H_\infty$. Integrating $s^{-7/2}$ over dyadic shells $s\gtrsim\rho$ gives the remaining bounds of (8). This also proves that the estimates are controlled by fixed smooth seminorms of the inputs.

## 4. Absence of a logarithm and evaluation

The only possible logarithm comes from $h_{10}$. Work at fixed $x\ne0$ on each near part of $H_\infty$. Its cutoff is constant for sufficiently small $\rho$. In the active near pair a coefficient of $j$ derivatives in $B_{v,il}$ is a linear combination of derivatives of order $3-j$ of $|y|^{-7}$ by [the cubic transfer numerator (8)](BFSS-First-Nonlinear-Force.md#3-computing-the-lower-charge-from-a-transfer-numerator). Its angular part has pure harmonic degree $3-j$ since trace derivatives vanish off zero. There are four possibilities.

* With the near tail, the near charge coefficient needs the Taylor term of degree $10-j$ in the remaining smooth factor. The tail is even and the combined parity is $(-1)^{3-j+10-j}=-1$.
* With a different tail the near coefficient needs degree $1-j$ since the other tail contributes nine ratio powers. This is negative or strictly below $3-j$.
* A far charge coefficient with the near tail can use only the constant term for order zero in the near variable after accounting for the full ten powers. More precisely all far derivatives in the charge act on the smooth wave with $x$ fixed, and the far expression is smooth in the near variable. Its value at zero pairs with the zero mean of the tail.
* With both factors far the near integral starts at nineteen.

Thus $h_{10}=0$. This is why there is no subtraction proportional to $\log k$ in (4).

By the continuous shell partition, the near and correction contribution to $k[G,C]$ is
$$
 k^{7/2}\int_0^\infty W^{-10}
   \big(L_W(kW)+K_W(kW)+\mathbf1_{W\ge1}H_\infty(kW)\big)\,\frac{dW}{W}.
$$
For $L_W,K_W$ subtract through order ten. After division by $k^{27/2}$ the remaining integrands tend to zero and are bounded by an integrable multiple of $W^{-1}$ on the allowed shells by (8). For the last term change variables to $\rho=kW$. Subtracting the lower powers produces explicit terms $k^{7/2+j}h_j/(10-j)$ for $j<10$, and the residual divided by $k^{27/2}$ tends to the first integral of (4). The other terms of order ten give exactly the two remaining integrals there. In particular the only possible earlier terms have exponents $7/2+j$, $j\le19/2$ in half steps. Their combined coefficients vanish successively by (7) with $2\epsilon<1/2$. This argument never discards a divergent moment in a single chart. It cancels the lower powers in the integrated expression. Equations (5)–(7) now give (1) and (2) on high incident degrees.

## 5. All incident polarizations and harmonics

Let $P$ project onto ordinary incident degrees at least four and let $U_I$ run over the ordered products of distinct normalized binary Clifford generators $\sqrt2 d_v$ in a real orthonormal label basis, including the empty product. Write $V_I$ for the corresponding products of $\sqrt2 d_{3,v}$. They are unitary smooth matrix multipliers. Form
$$
             M=2^{-16}\sum_I U_I P U_I^* .
$$
This is identity minus a finite-rank operator with smooth image. Its kernel is contained in degrees at most three, is invariant under rotations, and is invariant under every binary charge since left multiplication permutes the products up to signs. The orthogonal projection onto that kernel therefore obeys the [two-trace identity (4)](BFSS-All-Size-Amplitude.md#2-proof-inputs-and-angular-recovery). Its two zonal traces have degree at most three and satisfy
$$
             (1-x)^4 F_+=(1+x)^4 F_-.
$$
Coprimality forces both to vanish. The ordinary trace already gives zero rank by integration on the diagonal. Hence $M$ is invertible, with inverse preserving smooth data continuously. It only requires finite-dimensional inversion on the range of $1-M$.

For general incoming $f$ use
$$
          \boxed{\displaystyle
          \mathcal P(g,f)=2^{-16}\sum_I
           \mathcal P\big(V_I^* g,\ P U_I^* M^{-1} f\big) .}
 \tag{9}
$$
The right side uses (2) only. Indeed the [exact particle charges](BFSS-Particle-Space.md#3-the-32-charges) intertwine the physical scattering block, so the same formula holds for $B(k)$ before taking any limit. This proves (1) on all smooth data. The estimates use finitely many test seminorms. Uniformity on bounded smooth sets follows also by compactness in those finite norms and the uniform bounds after the cancellations. The continuous sesquilinear form specifies a distribution by the kernel theorem. It is nonzero by [the differentiated double pole](BFSS-Production.md#5-why-the-angular-tests-see-the-double-pole). $\square$

The order $27/2$ is the first nonzero order of the angular **distribution**. Individual packets can have zero coefficient. The result does not rule out larger operator norms on families that concentrate as $k$ varies. On the previously isolated graviton packets the [tree comparison](BFSS-Production.md#theorem-2-the-einstein-production-coefficient-on-these-tests) still applies. Extending that equality to the full formula requires evaluating the internal terms or otherwise determining them uniquely.

[Finite checks](checks/check_bfss_full_production.py) cover the integration margins, angular cancellations and a normalization test of the subtraction.
