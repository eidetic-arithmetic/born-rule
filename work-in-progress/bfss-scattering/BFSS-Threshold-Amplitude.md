# The complete leading low-energy amplitude of relative SU(2) matrix theory

The two-body threshold amplitude is determined by a single large-impact measurement and the exact algebra of the sixteen charges. We give the result in operator norm on an energy sphere, including large-angle scattering, the first partial wave, spin transport and exchange. No excision in momentum direction is needed. The operator is the undeformed physical BFSS Hamiltonian.

## 1. The answer

Let $k>0$ be the momentum length in the trace-orthonormal relative coordinate, $E=k^2/2$, and put $\omega=\sqrt2$. Write $\mathcal C$ for the exchange-allowed angular space with ordinary area measure as in [the stationary estimate](BFSS-On-Shell.md#1-energy-normalization-and-statement). The unitary $L(n)$ of [the charge representation](BFSS-Supersymmetric-Scattering.md#5-untwisting-the-clifford-action-and-exchange) implements $\gamma(n)$ on the slow Clifford generators. Multiplication by $L(n)^*$ takes $\mathcal C$ to even functions tensored with $\mathcal S$. Write $\sigma_\ell(k)$ for the exact phase on degree $\ell$ in this last representation, with $\mathbb S_2=W_+^*W_-$.

### Theorem 1. The threshold collision operator

There is a norm-continuous representative of $S(k)$ at all sufficiently small $k>0$. In the original spin variables,
$$
\boxed{\displaystyle
S(k)f(n')=f(n')+
 \frac{i k^9}{256\pi^4\omega^3}
 \int_{S^8}\frac{L(n')L(n)^* f(n)}
                    {1-(n'\cdot n)^2}\,d\Omega(n)
 +\big(\mathcal R(k) f\big)(n'),\qquad
 \|\mathcal R(k)\|\le C k^{11}.}
\tag{1}
$$
Equivalently, **uniformly over all even $\ell\ge0$**,
$$
\boxed{\displaystyle
\sigma_\ell(k)=1+
\frac{i k^9}{\omega^3(\ell+1)(\ell+2)(\ell+3)(\ell+4)(\ell+5)(\ell+6)}
                  +O(k^{11}).}
\tag{2}
$$
In particular
$$
\|S(k)-1\|=\frac{k^9}{720\omega^3}+O(k^{11}).
\tag{3}
$$
This is an absolute operator error. Equation (2) by itself gives no relative error bound as $\ell$ grows arbitrarily fast with $1/k$. The eigenvalue difference speed is $\omega k$ in the coupling-one conventions. The normalization of (1) uses ordinary area measure on the full sphere.

The input specific to the interaction strength is the [fixed-speed line integral (10)](BFSS-Fixed-Speed.md#5-matching-determines-the-symbol-integral), matched there to the [fast oscillator calculation](BFSS-Fast-Phase.md#4-the-cancellation-and-the-integral). The input about the core is the [on-shell norm estimate](BFSS-On-Shell.md#theorem-1-high-orbital-compression-at-threshold). That estimate does not require the answer to any low orbital scattering problem.

## 2. A trace relation on the full sphere

Let $\mathcal E f(n)=(f(n)+\Pi f(-n))/2$ on the full spinor sphere and extend $S(k)-1$ by zero on the complement of $\mathcal C$. All identities can be used at each sufficiently small $k>0$ by [the continuous stationary formula](BFSS-On-Shell.md#3-exact-stationary-identity). The [sixteen-charge theorem](BFSS-Supersymmetric-Scattering.md#theorem-1-one-phase-per-even-orbital-harmonic) implies the kernel identity
$$
k^{-9}(S(k)-1)\mathcal E(n',n)
             = L(n')L(n)^*\,s_k(n',n)
$$
where $s_k$ is a scalar rotation-invariant kernel on the sphere, even in each variable. Here and below the formula refers to the kernel of the whole operator on the left. Kernels may be distributions. Write $t=n'\cdot n$, and $T_k$ for the normalized spin trace of this extended and rescaled operator, with $\operatorname{tr}(1)=1$. The trace is a bounded map on operators by averaging diagonal spin entries.

The relative orthogonal transformation $\gamma(n')\gamma(n)$ rotates eight orthogonal two-planes by the angle between $n$ and $n'$, with orientations chosen as in [the eight-plane calculation (13)](BFSS-Exterior-Charges.md#4-a-polynomial-test-on-the-energy-shell). The scalar part of its spin lift is the eighth power of the half-angle cosine, with sign fixed at the diagonal. The normalized spin trace selects this part since every nonidentity Clifford monomial in distinct generators has trace zero. Thus
$$
T_k(t)=\frac{(1+t)^4}{16}s_k(t),\qquad
\mathcal D T_k(t):=(1-t)^4 T_k(t)-(1+t)^4 T_k(-t)=0 .
\tag{4}
$$
Here $T(-t)$ denotes reflection in one sphere argument. Multiplication of a kernel by a fixed smooth function of both variables is bounded in the operator norm. For instance extend the multiplier smoothly to a compactly supported function in the two ambient Euclidean variables, and Fourier invert. Its Fourier transform is integrable and the two exponential multipliers are unitary on the two sides. Therefore $\mathcal D$ is a bounded map on operators. The inverse step
$$
s_k(t)=\frac{16(T_k(t)+T_k(-t))}{(1+t)^4+(1-t)^4}
\tag{5}
$$
is bounded as well.

Every rotation-invariant scalar operator is diagonal by ordinary harmonic degree, by multiplicity one. Its compression to degrees zero through two has a polynomial kernel of degree at most two in $t$, by the addition formula. On that three-dimensional space $\mathcal D$ is injective. Indeed $(1-t)^4 p(t)=(1+t)^4 p(-t)$ forces $(1+t)^4$ to divide $p(t)$. In particular $\mathcal D$ has bounded inverse on its image there. This is the mechanism for recovering precisely the data lost by the high orbital compression.

## 3. The singular part of the exterior coefficient

We compute the form of the ordinary spin trace of the high orbital limit. Extend $V$ from the punctured center space to a distributional differential operator, as follows. Use symmetric Weyl order, so its symbol is a sum of terms $v_j(c,a)$ homogeneous in $c$ of degree $j-11$ and polynomial of degree $j$ in $a$, $0\le j\le4$. Such ordering follows by moving derivatives through coefficients, preserving weight. The top term is unchanged. Take the finite part at $\epsilon=0$ of $|c|^\epsilon v_j$ if $j\le2$, and the locally integrable extension otherwise. To define the finite part, integrate in radius near zero, subtracting the Taylor polynomial of a test through degree $2-j$ and integrating those finitely many powers separately. There is at most a simple pole at zero in $\epsilon$, with residue a derivative of delta of order $2-j$. This procedure is rotation and exchange covariant.

Write
$$
\mathcal V(q,a)=(2\pi)^{-9}\int e^{-iq\cdot c}
                        \sum_{j=0}^4 v_j(c,a)\,dc ,
\tag{6}
$$
in this prescription. In momentum variables $q=p'-p,\ a=(p'+p)/2$ this is the two-sided Fourier kernel of $V$. For fixed $a$ the transform at degree $j$ is smooth off $q=0$ and homogeneous of degree $2-j$ there, with a possible additional term $\log |q|$ times a polynomial of degree $2-j$ for $j\le2$. These statements follow by scaling the finite-part formula, since the residue has polynomial transform, and by integration by parts on dyadic annuli at infinity. They hold with locally integrable functions across $q=0$: the degrees are at least $-2$, and a difference supported at zero would have degree at most $-9$, incompatible with this scaling law.

At $|p'|=|p|=1$ the kernel of the uncompressed exterior pairing on the exchange space can thus be computed, on the high tests of (2) of the on-shell theorem, using
$$
\frac12\left(\mathcal V(n'-n,(n'+n)/2)
            +\mathcal V(n'+n,(n'-n)/2)\Pi\right).
\tag{7}
$$
Indeed the extension commutes with exchange, so one factor $\mathcal E$ suffices. For rigor one can multiply the Weyl symbol by a smooth cutoff in $c/R$, equal to one near zero, then take $R\to\infty$. In position variables all resulting terms converge on high inputs by [the annular bounds](BFSS-On-Shell.md#4-the-first-pairing-and-the-homogeneous-coefficient), also when a derivative hits the cutoff, which costs $O(R^{-1})$. The Taylor subtractions at the origin vanish on these inputs since each wave vanishes through degree two. In transfer variables the cutoff convolves (6) in $q$ with a Schwartz approximate identity of width $R^{-1}$. On $|q|\le2$, $|a|\le1$ the convolution is bounded by $C(1+|q|^{-2})$ uniformly for $R\ge1$, by splitting at $|q|/2$ or scaling for $R|q|\le1$. At infinity (6) has at most polynomial growth. The displayed bound is integrable uniformly in either sphere variable at the forward and reflected poles, proving the formula by dominated convergence on smooth tests and boundedness. In particular no arbitrary distribution on the sphere diagonal is introduced.

The two scalar traces $\operatorname{tr}\mathcal V$ and $\operatorname{tr}(\mathcal V\Pi)$ are rotation invariant. On $a\perp q$, invariance under the stabilizer of $q$ makes the dependence on $a$ a polynomial in $|a|^2$. Thus each trace is of the form
$$
c_4\,\frac{|a|^4}{|q|^2}
 +(c_2+d_2\log|q|)|a|^2+(c_0+d_0\log|q|)|q|^2 ,
\tag{8}
$$
with possibly different constants in the two traces. The first coefficients can be determined without the lower-order symbol.

For $a\ne0$, on $a^\perp$ the integral of the top symbol along each line is exactly
$$
\int_{\mathbb R} v_4(y+s a,a)\,ds
          =-\omega^{-3}|a|^3 |y|^{-6}\,1,\qquad y\perp a,\quad y\ne0 .
$$
This is [the matched line integral](BFSS-Fixed-Speed.md#5-matching-determines-the-symbol-integral) by homogeneity. It is locally integrable at zero in dimension eight, also when taking absolute values before integrating, by the $|c|^{-7}$ bound. Fourier transformation along $a^\perp$ gives for $q\perp a$, $q\ne0$,
$$
(2\pi)^{-9}\int e^{-iq\cdot c} v_4(c,a)\,dc
       =-C_*\frac{|a|^4}{|q|^2}\,1,\qquad
C_*=\frac{2\pi^4}{(2\pi)^9\omega^3}=\frac{1}{256\pi^5\omega^3}.
\tag{9}
$$
Indeed the longitudinal measure contributes $|a|$. The nonunitary eight-dimensional Fourier transform of $|y|^{-6}$ is $6|S^7|/|q|^2=2\pi^4/|q|^2$ by the flux of its negative Laplacian. To restrict the original transform, test away from zero transverse momentum with an approximate delta in longitudinal momentum; dominated convergence on the position side follows from the integrated absolute bound just given and the transverse Schwartz test. Thus $c_4=-C_*$ for the ordinary trace, $c_4=0$ for the parity trace since $\operatorname{tr}\Pi=0$.

## 4. Determining the entire angular kernel

Let $T_*$ be the scalar kernel obtained by taking the normalized trace of (7) times $-2\pi i$. By (8)–(9), on the unit sphere it has the form
$$
T_*(t)=\frac{b}{1-t}+p_1(t)+u_1(t)\log(1-t)+v_1(t)\log(1+t),
\qquad b=\frac{\pi i C_*}{2},
\tag{10}
$$
where the subscript denotes polynomial degree at most one. For the pole use $|q|^2=2(1-t)$, $|a|^2=(1+t)/2$ and the exchange factor $1/2$ in (7). The reflected term has no pole by the parity trace. All equations with these locally integrable kernels can also be read as operator identities.

By [the high compression theorem](BFSS-On-Shell.md#theorem-1-high-orbital-compression-at-threshold), projection onto scalar degrees at least three on both sides of $T_k-T_*$ gives norm $O(k^2)$. This follows by taking the normalized spin trace, which commutes with ordinary harmonic projection, including for the extension by zero. Scalar rotation invariance leaves no cross terms between these and the three lower degrees. We have therefore proved
$$
T_k=T_*+p_{2,k}+O_{\rm op}(k^2)
\tag{11}
$$
for some polynomial kernel of degree at most two, with no initial size assumption on its coefficients.

Apply (4). Since the range of $\mathcal D$ on the polynomials in (11) is closed and its inverse there is bounded, there exists a unique polynomial $p_2$ such that $\mathcal D(T_*+p_2)=0$, and $\|p_{2,k}-p_2\|=O(k^2)$. In detail, $\mathcal D p_{2,k}\to-\mathcal D T_*$ in operator norm with that rate. This argument rules out additional low orbital contributions at any larger scale.

Set $T=T_*+p_2$. The coefficient of $\log(1-t)$ in $\mathcal D T$ must vanish identically:
$$
(1-t)^4 u_1(t)=(1+t)^4 v_1(-t).
$$
Indeed all other terms are analytic near $t=1$, and no nonzero polynomial times this logarithm extends analytically. Equality of the operators implies equality of the smooth kernels on $-1<t<1$. The two relatively prime fourth powers force $u_1=v_1=0$. Thus $T=N(t)/(1-t)$ for a polynomial $N$ of degree at most three with $N(1)=b$. Equation (4) now gives
$$
(1-t)^3 N(t)=(1+t)^3 N(-t),\qquad N(t)=\frac{b}{8}(1+t)^3 .
$$
These kernels are integrable also at both endpoints on the sphere. Applying the bounded inverse operation (5) to (11) proves
$$
s_k(t)=\frac{2b}{1-t^2}+O_{\rm op}(k^2).
$$
Since $2b=\pi i C_*$, this proves (1) after undoing the spin change. The argument recovered the low orbital data using only the exact scattering symmetry and the other orbital data. In particular no regularity of the unknown pointwise scattering kernel was assumed.

## 5. The partial waves

On even functions the kernels $(1-t^2)^{-1}$ and $(1-t)^{-1}$ act identically. For degree $\ell$ let $P_\ell^{(3,3)}$ be the Jacobi polynomial with $P_\ell^{(3,3)}(1)=\binom{\ell+3}{3}$. The scalar multiplier of the second kernel is
$$
\frac{|S^7|}{P_\ell^{(3,3)}(1)}
     \int_{-1}^1 (1-t^2)^3\frac{P_\ell^{(3,3)}(t)}{1-t}\,dt .
$$
Use the Rodrigues expression for $(1-t^2)^3 P_\ell^{(3,3)}$ and integrate by parts $\ell$ times. The endpoint terms vanish by the powers $3+\ell$ in the differentiated polynomial. The integral becomes
$$
2^{-\ell}\int_{-1}^1 (1-t)^2(1+t)^{\ell+3}\,dt
     = 2^6\,\frac{2!(\ell+3)!}{(\ell+6)!}.
$$
Multiplying by the prefactor gives $256\pi^4\ell!/(\ell+6)!$. This proves (2), and its largest eigenvalue magnitude occurs at zero, giving (3). $\square$

[Exact checks](checks/check_bfss_threshold_amplitude.py) test the missing-degree reconstruction, logarithmic coefficients, the normalization from the transverse flux, and the first partial waves by direct polynomial integration. The result is at finite matrix size two. It determines an interaction in a nonperturbatively defined model without deriving an equivalence between this model and an uncompactified gravitational theory.
