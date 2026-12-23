# All binary tails of a finite BFSS threshold state

A normalizable zero state at finite size can extend far out along several commuting strata. We prove that to leading order in the physical norm it has a sum of **binary** tails with constant coefficients. This separates the problem of computing the splitting strengths from the problem of verifying that such strengths exist. The proof uses the whole annulus compactness of OpenAI and an estimate with a finite number of tests in the two-block channels.

## 1. Result and conventions

Fix $N\ge2$ and unit internal zero states $\Phi_m$ for $1\le m\le N$ as in [OpenAI, Theorem 1.1 and Proposition 2.5](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). They are even singlets, with $\Phi_1=1$. Use the undeformed coupling-one relative systems. For each unordered binary split $\pi=(a,b)$, $a\le b$, $a+b=N$, write
$$
\mu_\pi=ab/N,\quad c=\sqrt{\mu_\pi}(x_a-x_b),\quad R=|c|,\quad r=|X|.
$$
Use the unitary Jacobi fermion convention of [the particle space](BFSS-Particle-Space.md#2-proof-of-the-factorization). Denote by $J_\pi$ the scalar-center lift, including both internal zero states, with a fixed small tube opening and a cutoff near the origin. Use full Euclidean center norm also for equal sizes, imposing the exchange rule there. The corresponding factor $\sqrt2$ on the quotient is included in $J_\pi$. Choose disjoint tubes for different binary lists, possible by the compact disjoint binary strata on the commuting unit sphere. Write
$$
y(c)=R^{-9}Y(\widehat c)
$$
for the normalized angular singlet of [the absolute two-body theorem](BFSS-Bound-State-Tail.md#theorem-1-absolute-tail-and-sharp-moment), with the same phase in each center module. The center charge of any real spinor annihilates $y$ off zero by [the free tail equation](BFSS-Three-Color-Source.md#3-three-free-constituents-and-the-source-on-a-labeled-pair).

### Theorem 1. Expansion in the physical norm

There are unique complex numbers $a_\pi$ such that
$$
\boxed{\displaystyle
 \Phi_N=\sum_{\pi=(a,b)} a_\pi J_\pi y+\eta,\qquad
 (1+r)^\alpha\eta\in L^2\quad(0\le\alpha<11/2).}
\tag{1}
$$
The coefficients are independent of the tube openings and radial cutoffs for the fixed phases. Consequently, for each $0<\epsilon<1$,
$$
\begin{split}
\Pr_{\Phi_N}(r>L)
   &=\frac{L^{-9}}9\sum_{\pi}|a_\pi|^2+O_\epsilon(L^{-10+\epsilon}),\\
\int_{r\le L} r^9 |\Phi_N(X)|^2\,dX
   &=\left(\sum_{\pi}|a_\pi|^2\right)\log L+O(1).
\end{split}
\tag{2}
$$
In particular $\|\Phi_N\|_{r\asymp L}\le C L^{-9/2}$ at every size. This theorem alone permits a coefficient to vanish. It applies to the actual zero state without any hypothesis on a higher-size scattering amplitude.

## 2. A weak first-order equation on a binary annulus

Write $\mathsf U_L f(c)=L^{-9/2}f(c/L)$, and let $D$ be a unit-spinor center charge. Let $f$ be a smooth test supported in a fixed annulus $0<c_0<|c|<C_0$. Impose exchange if appropriate. The [third-order comparison](BFSS-Unequal-Separations.md#theorem-1-third-order-decay-in-the-minimum-separation) for $\pi$ gives a differential lift $I_\pi$ such that
$$
\|(Q I_\pi-I_\pi D)\mathsf U_L f\|\le C L^{-3}\|f\|_{H^5},
\qquad
\|(I_\pi-J_\pi)D\mathsf U_L f\|\le C L^{-2}\|f\|_{H^5}.
\tag{3}
$$
Use matching cutoffs as in that proof. One can decrease the opening by any fixed factor there. Changing it for the uncorrected lift costs $O(L^{-2})$ on these tests by the internal second moments and the external Gaussian. All outputs have support in a fixed enlarged physical annulus $r\asymp L$, since the construction is differential in the center. Put $f_\pi=J_\pi^*\Phi_N$. Pair (3) with $\Phi_N$ using $Q\Phi_N=0$ and [the moments below $9/2$](BFSS-Cluster-Moments.md#1-zero-modes-and-the-annular-estimate). It follows that
$$
|\langle\mathsf U_L^* f_\pi,D f\rangle|
             \le C_\epsilon L^{-11/2+\epsilon}\|f\|_{H^5}.
\tag{4}
$$
The factor $L$ in passing to the scaled charge has been included.

By rotation covariance $f_\pi=g_\pi(R)Y(\widehat c)$, since the only scalar harmonic matched by the slow spin module is the 44 at degree two. Distributionally on the punctured space,
$$
D(gY)=-i\theta(\gamma(\widehat c)v) Y(\widehat c)
                        (g'+9g/R) .
$$
This uses $Dy=0$ and the product rule. The angular factor has squared norm $1/2$ in area measure. Testing (4) against this fixed smooth angular factor times radial functions shows that on any fixed bounded log-radius interval the derivative of
$$
b_L(s)=(L e^s)^9 g_\pi(L e^s)
$$
is bounded in $H^{-5}$ by $C_\epsilon L^{-1+\epsilon}$. Indeed $\mathsf U_L^* f_\pi$ has radial coefficient $L^{9/2}g_\pi(L e^s)$, and the change of variable and powers of $e^s$ are smooth on the interval. The same test is exchange-allowed for an equal pair.

Fix a smooth compactly supported radial test $\rho$ of integral one in $s$. Any compactly supported smooth $\psi$ of integral zero on a larger interval has a compactly supported primitive with $H^5$ norm bounded by $C\|\psi\|_{H^4}$. Thus $b_L$ differs in tests from its $\rho$ average by at most $C_\epsilon L^{-1+\epsilon}\|\psi\|_{H^4}$ after subtracting the integral part of a general test. The averages at $L$ and $2L$ differ by this same order, since $b_{2L}(s)=b_L(s+\log2)$. Dyadic summation gives a limit $a_\pi$, with the same error. Translations of $\rho$ by at most $\log2$ give the same bound uniformly, proving the limit for all real $L\to\infty$. Returning to the annulus,
$$
|\langle\Phi_N-a_\pi J_\pi y,J_\pi\mathsf U_L f\rangle|
              \le C_\epsilon L^{-11/2+\epsilon}\|f\|_{H^5}.
\tag{5}
$$
Here the fiber scalar $J_\pi^*J_\pi$ differs from identity by $O(L^{-4})$ on that annulus by the second internal norm moments and Gaussian cutoff. The estimates and the coefficient in (5) are independent of the fixed small opening by the same tail argument.

## 3. An annulus estimate after testing the binary components

Fix a log length $A_0>0$ and $c_*<32$. There are finitely many smooth center tests $h_{\pi,j}$ supported on $1<|c|<e^{A_0}$, and constants $C,L_0$, such that for every physical form vector $F$ supported on $L<r<e^{A_0}L$, $L\ge L_0$,
$$
\|Q F\|^2+C L^{-2}\sum_{\pi,j}
       |\langle F,J_\pi\mathsf U_L h_{\pi,j}\rangle|^2
                       \ge c_*\,\|F/r\|^2 .
\tag{6}
$$
No rotation restriction is required. Suppose this fails. Take increasing finite sets exhausting a countable dense family in the binary center spaces, with penalty constants and minimum radii tending to infinity. A violating sequence normalized to ordinary norm one has bounded scaled energy and every fixed such overlap tends to zero. Apply [the annular extraction (6)](BFSS-Infrared-Spectrum.md#2-passing-the-whole-annulus-problem-to-the-center-spaces) from OpenAI Propositions 6.3, 6.5 and Lemma 6.4. The limiting binary profiles vanish by the test identities. The scalar-center lifts give the same tests as in that extraction because the internal zero states are scaled to fixed physical size, and evaluation of the external fast section there differs from the scalar one by $O(|Y_{\rm int}|/L)$ on bounded internal profiles, with the tails removed by approximation. The permutation normalization is the unitary one fixed above.

All remaining proper center dimensions are at least 18. By [the radial log-coordinate calculation](BFSS-Infrared-Spectrum.md#3-separation-and-optimality) their weighted Dirichlet quotients are at least $(18-2)^2/8=32$. The norm identities exhaust the annulus, and the weighted norm in scaled variables is bounded below by $e^{-A_0}$. The lower bound in the extraction contradicts the violation of (6). If there are no remaining profiles the norm identity already contradicts normalization. This proves (6).

## 4. Converting the weak asymptote into a strong one

First subtract the **corrected** lifts:
$$
u=\Phi_N-\sum_\pi a_\pi I_\pi y .
$$
The origin is cut off, and this expression is well defined by the local differential formula with the same exterior cutoffs as in (3). On each large shell apply the estimates to $y$ multiplied by a smooth radial cutoff equal to one on a larger center shell. Since $Dy=0$ there and a derivative of $y$ costs $C/L$ relative to its annular scale, we have
$$
\|Q u\|_{r\asymp L}\le C L^{-15/2},\qquad
\|(I_\pi-J_\pi)y\|_{r\asymp L}\le C L^{-11/2}.
\tag{7}
$$
These statements follow from the two inequalities of the third-order comparison and $\|y\|_{R\asymp L}=O(L^{-9/2})$. Approximate at infinity with cutoffs to see $u\in D(Q)$. By disjointness of the binary tubes, (5) therefore holds for $u$ in the first slot with the same bound for every $\pi$. Also $\|u\|_{r\asymp L}=O_\epsilon(L^{-9/2+\epsilon})$ by the existing moment estimate.

For $0\le\alpha<11/2$ choose a fixed inner cutoff supported beyond the radii needed in (6) and set, outside its compact transition,
$$
b_M(r)=\left(\frac{r}{1+r/M}\right)^{\alpha+1},
\qquad M\ge1 .
$$
Include the inner cutoff in $b_M$ and take it to be one as a cutoff on sufficiently large radii. For any smooth fixed log-shell bump $\chi(r/L)$ and any of the finitely many tests in (6) we have
$$
|\langle\chi(r/L)b_M(r)u,J_\pi\mathsf U_L h_{\pi,j}\rangle|
                 \le C_\epsilon L^{\alpha+1} L^{-11/2+\epsilon}.
\tag{8}
$$
In fact replace the multiplier in the second slot by $\chi(R/L)b_M(R)$. Its derivatives in scaled center variables are bounded through every fixed order by $C L^{\alpha+1}$ on the annulus, uniformly in $M$, so use (5) for $u$. The replacement error on the test is at most $C L^{\alpha+1} L^{-2}$ in norm: the exact slice identity $r^2=R^2+|Y_{\rm int}|^2+|z|^2$ and comparability on this support reduce it to the second norm moments of the internal and fast profiles. Pairing with the enlarged-shell norm of $u$ proves (8). Finitely many inner transitions have uniform bounds too.

Use a smooth partition in squares along $\log r$ into intervals of length $A_0$ with summed squared derivatives bounded by $C/A_0^2$ in that variable, as in [the exterior Hardy proof](BFSS-Infrared-Spectrum.md#3-separation-and-optimality). Apply (6) to the localized $b_M u$. The sum of penalties is bounded independently of $M$ by (8), choosing $\epsilon$ so that $\alpha+\epsilon<11/2$. Indeed the scales are geometric and each contribution is bounded by $C_\epsilon L^{2\alpha-11+2\epsilon}$. Localization of the charge square gives
$$
(c_*-C/A_0^2)\|b_M u/r\|^2\le \|Q(b_M u)\|^2+C' .
$$
These estimates can be applied first to finite intervals and summed by the charge product rule for bounded $b_M$. On the other hand,
$$
\|Q(b_M u)\|\le C'+\frac{\alpha+1}{\sqrt2}\|b_M u/r\|
$$
by (7), the inner cutoff and the bound on the logarithmic derivative. Choose $c_*<32$ and then $A_0$ sufficiently large so that $c_*-C/A_0^2>(\alpha+1)^2/2$. Absorb and let $M\to\infty$. Thus $(1+r)^\alpha u\in L^2$. The second estimate of (7) proves the same result for the remainder using $J_\pi$, as claimed in (1).

## 5. Probability and normalization

Each nonzero lifted term has norm asymptotic $|a_\pi| L^{-9/2}/3$ on $R>L$. The squared norm estimate follows by $\int_L^\infty R^{-10}dR=L^{-9}/9$ and the internal and normal cutoff errors from Section 2. Replacing $R>L$ by $r>L$ costs $O(L^{-11})$ in squared norm for a single unweighted tail. Indeed $R\asymp L$ in the extra region and the fiber probability there is bounded by
$$
\min\left(1,\frac{C}{(L^2-R^2)^2}\right)
$$
using the fourth probability moment of $|Y_{\rm int}|+|z|$. Its integral in $R$ is $O(1/L)$ on this interval. Disjointness and the first tail norm asymptotic also prove uniqueness of the coefficients in (1). The remainder with $\alpha=11/2-\epsilon$ contributes at most $O_\epsilon(L^{-10+\epsilon})$ to the squared tail norm including cross terms. Integration of the probability tail proves the moment assertion in (2). $\square$

[Checks](checks/check_bfss_binary_tails.py) test the moment ranges, the radial scaling and the gap in the weighted annulus calculation.
