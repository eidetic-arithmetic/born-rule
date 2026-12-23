# The absolute two-body BFSS bound-state tail from scattering

The leading angular scattering operator determines a normalization of the **exact zero state**. We use the unique even singlet of [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*, Theorem 1.1 and Proposition 2.5](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf) at $N=2$, with coupling one. The calculation fixes the probability far out in the commuting valley from a pole of the exterior interaction and the exact scattering symmetries.

## 1. Tail law

Let $\phi$ be the unit zero state, $|X|$ the trace-orthonormal Euclidean norm of the nine relative matrices, and $c=r n$ the [two-body center coordinate](BFSS-Open-Channels.md#2-a-tube-with-no-radial-cross-derivatives) with $r$ the largest singular value. Let $J$ be the usual cut fast ground section in the unitary flat center density $dc$. The singlet angular line is spanned by a unit vector $Y(n)$ in $\mathcal Y_2\otimes\mathbf{44}$, normalized by $\int_{S^8}\|Y(n)\|^2\,d\Omega=1$. Indeed the [slow module](BFSS-Open-Channels.md#6-finite-representation-rule) consists of the $44,84,128$ with just one scalar harmonic representation, the $44$. We use the full sphere with exchange imposed.

### Theorem 1. Absolute tail and sharp moment

For some constant $a$ depending in phase on the choices of $\phi,Y$,
$$
\boxed{\displaystyle
\|\mathbf 1_{\{R<|X|<2R\}}\big(\phi-a J(r^{-9}Y)\big)\|
         = O(R^{-6}),\qquad |a|^2=1890\sqrt2 .}
\tag{1}
$$
Consequently
$$
\boxed{\displaystyle
\Pr_\phi\{|X|>R\}=210\sqrt2\,R^{-9}+O(R^{-21/2}),\qquad
\int_{|X|\le R}|X|^9|\phi(X)|^2\,dX=1890\sqrt2\,\log R+O(1).}
\tag{2}
$$
In particular the [moment bound below order $9/2$ in norm](BFSS-Cluster-Moments.md#1-zero-modes-and-the-annular-estimate) has the exact endpoint at size two. The factor in (1) uses the unitary center measure, including the orientation and color normalization. It is not a coefficient in the untransformed ambient spinor density.

## 2. Which part of the angular amplitude detects a zero state?

Use $I,Z=HI-Ih,\Gamma_k^*,Z_k=Z\Gamma_k^*$ and the energy normalization of [the stationary formula (6)](BFSS-On-Shell.md#3-exact-stationary-identity). Put $P_0=|\phi\rangle\langle\phi|$ on the physical space and $P_2$ for ordinary orbital degree two on the spinor sphere. On the range of $P_2$ with exchange imposed,
$$
k^{-11/2}\Gamma_k^* f\longrightarrow F_f(c)
     =-\alpha r^2 f(n),\qquad
\alpha=\frac{\Omega}{99(2\pi)^{9/2}},\quad \Omega=|S^8|=\frac{32\pi^4}{105},
\tag{3}
$$
locally with all derivatives. Expand the exponential and use the fourth coordinate moment of area, $\Omega(\delta_{ij}\delta_{lm}+\delta_{il}\delta_{jm}+\delta_{im}\delta_{jl})/(9\cdot11)$, on a traceless quadratic. In particular $h F_f=0$.

In the dilation graph $D(A)$ one has
$$
k^{-11/2}Z_k f\longrightarrow Z F_f .
\tag{4}
$$
Indeed in [the annular inequalities (3)–(4)](BFSS-On-Shell.md#2-bounds-on-spherical-waves-and-the-source), replace the vanishing order three by two. Up to $R=1/k$ the rescaled bound for the $l$-th wave derivative is $C R^{2-l}$. The rescaled source with zero or one dilation on it thus costs at most $C R^{9/2+2-11}$ per large dyadic shell in norm. Beyond $1/k$ the original unscaled norm is $O(k^{10})$. These bounds prove (4) by truncation.

For fixed $u,v\in D(A)$ the [uniform boundary bound](BFSS-Threshold-Resolvent.md#theorem-1-scaled-limiting-absorption) also implies
$$
k^2\langle u,(H-k^2/2-i0)^{-1}v\rangle
                    \longrightarrow -2\langle u,P_0 v\rangle .
\tag{5}
$$
Here is the boundary justification. At fixed $\epsilon>0$ replace $1/2$ by $z=1/2+i\epsilon$. The spectral theorem and dominated convergence give $-z^{-1}\langle u,P_0 v\rangle$. The convergence to the boundary of the weighted **scaled** resolvents is uniform in small $k$. In fact the [positive-commutator proof (9)–(10)](BFSS-Spectral-Type.md#5-resolvent-boundary-values-from-a-positive-commutator) used in that bound approximates the weighted resolvents by regularized ones at parameter $\eta>0$, with a uniform error $C(\eta^{s-1/2}+\eta^{1/7})$, $1/2<s\le1$. The regularized resolvents have a uniform Lipschitz bound in the spectral parameter for fixed $\eta$, by their $C/\eta$ inverse bound and the inverse identity. The change to $(1+z)^{-1}$ is uniformly smooth in this neighborhood. First fix $\eta$, then send $\epsilon$ to zero, then $\eta$ to zero. This proves (5), including for varying inputs converging in $D(A)$ by the uniform norm bound.

The first pairing of the stationary formula, on two degree-two waves, is
$$
\langle I\Gamma_k^* f,Z_k g\rangle =
 k^9 \langle \Gamma_1^* f,V\Gamma_1^* g\rangle + o(k^9).
\tag{6}
$$
For clarity, in [the homogeneous pairing calculation](BFSS-On-Shell.md#4-the-first-pairing-and-the-homogeneous-coefficient) the small-radius shell bound at weight $m$ is now $C k^{11} R^{13-m}$. For $m=11$ it is summable down to zero, and for the errors $m\ge14$ it is summable from one up to $1/k$. The large-radius estimate is unchanged. Consequently the homogeneous coefficient with its Fourier prescription still gives (6). The contact derivatives of total order at most two act on a product vanishing to order four.

Define the number
$$
|\eta_0|=|\langle\phi,Z F_Y\rangle| .
$$
By rotation covariance, the map $f\mapsto P_0 Z F_f$ on degree two is supported on the single singlet line. Equations (4)–(6) and [the exact stationary identity](BFSS-On-Shell.md#3-exact-stationary-identity) prove that **after subtracting the exterior term** the leading scaled operator compressed to degree two is
$$
-4\pi i\,|\eta_0|^2 |Y\rangle\langle Y| .
\tag{7}
$$
The factor two and the sign use $E=k^2/2$ and the resolvent $(H-E-i0)^{-1}$.

## 3. Computing the residue from one polynomial coefficient

Take the normalized spin trace on the full sphere, extending by zero off the exchange space. Its value on the projector in (7) is
$$
\frac{P_{\mathcal Y_2}(n',n)}{256\cdot44}
    =\frac{9t^2-1}{8\cdot256\,\Omega},\qquad t=n'\cdot n .
\tag{8}
$$
Indeed the partial trace of the normalized singlet projector is scalar of trace one on the irreducible harmonic space, and the normalized zonal polynomial of degree two is $(9t^2-1)/8$.

By [the angular reconstruction](BFSS-Threshold-Amplitude.md#4-determining-the-entire-angular-kernel), the limiting trace of $k^{-9}(S(k)-1)$ is
$$
T(t)=\frac{b(1+t)^3}{8(1-t)},\qquad
 b=\frac{\pi i C_*}{2},\qquad C_*=\frac{1}{256\pi^5\omega^3},\quad\omega=\sqrt2 .
$$
The exterior trace with the same stationary prefactor is $b/(1-t)$ plus a polynomial of degree at most one. The possible logarithms in that trace were shown to vanish in the same reconstruction. The difference thus has quadratic coefficient $-b/8$, unchanged by extracting its degree-two harmonic. This is exactly the trace of (7) after the two projections, since the spin trace commutes with orbital compression. From (8),
$$
-4\pi i|\eta_0|^2\frac9{8\cdot256\,\Omega}=-\frac b8,\qquad
\boxed{\displaystyle |\eta_0|^2=\frac{32 C_*\Omega}{9}
                  =\frac{\sqrt2}{945\pi}.}
\tag{9}
$$
The residue is positive in squared modulus. The calculation uses an angular contribution which would be lost by measuring only the forward pole of the final scattering kernel.

## 4. A radial equation for the lifted coefficient

Write the distributional adjoints of the differential lifts on $\phi$ as
$$
I^*\phi=g(r)Y(n),\qquad -Z^*\phi=s(r)Y(n).
$$
These are smooth on the exterior and vanish on an inner ball by the cutoffs. The angular dependence follows by rotation covariance and uniqueness of the singlet. Since $H\phi=0$, in the radial measure $r^8dr$ we have
$$
-\tfrac12\left(g''+\tfrac8r g'-\tfrac{18}{r^2}g\right)=s .
\tag{10}
$$

We give quantitative bounds for these adjoints. At large $R$ use $\|\cdot\|_R$ for an annular norm at $r\asymp R$ and $\|\cdot\|_{R,+}$ for the physical norm on a fixed enlargement in $|X|$. Then
$$
\|(I-J)^*\phi\|_R\le C R^{-3/2}\|\phi\|_{R,+},\qquad
\|s\|_R\le C R^{-5}\|\phi\|_{R,+}.
\tag{11}
$$
In fact the [scaled elliptic estimate (14)](BFSS-Unequal-Separations.md#8-internal-regularity-and-cutoffs) bounds each of up to six physical derivatives of $\phi$ by $C R^{1/2}$ per derivative on enlarged shells. In a regular frame, a $c$ derivative of the pullback at fixed scaled normal coordinate differentiates $X$ along a bounded vector: the angular frame term is $O(|Y_{\rm nor}|/R)$ for normal coordinate $Y_{\rm nor}$, and the dilation of that coordinate has the same bound. Each further derivative of the vector costs $C/R$ by the homogeneous tube charts. The logarithmic density derivatives cost $C/R$ as well. One can use a finite smooth angular partition. This gives the same derivative bound in the flat pullback on the support of the lifted coefficients. Integrate by parts in $c$ and use fiber Cauchy–Schwarz. In (2) of [the exterior estimate](BFSS-Exterior-Charges.md#theorem-1-the-first-possible-exterior-force), the coefficients of $I-J$ for positive order $l$ cost $R^{-2l}$, and for $l=0$ cost $R^{-3/2}$. In $Z$ the weakest resulting power is $R^{-7}R^2$ at order four in $JV$; all remainder terms satisfy (11) by their exponents in (1) there. Differentiating coefficients preserves these bounds, using the finite scaled moments. This proves (11).

Initially $\|\phi\|_{R,+}\le C_\epsilon R^{-9/2+\epsilon}$ for every small $\epsilon>0$ by the moment theorem. In particular $g\in L^2(r^8dr)$ and $\int r^{10}|s(r)|\,dr<\infty$. Integration by parts using (3) gives
$$
|\eta_0|=\alpha\left|\int_0^\infty r^{10}s(r)\,dr\right|.
\tag{12}
$$
One can first cut off $F_Y$ at infinity: the extra derivative terms in $Z$ where the cutoff changes obey the same summable bounds as the limit source in (4). This justifies (12) for the growing solid harmonic.

The homogeneous solutions of (10) are $r^2,r^{-9}$. Regularity at zero and the square-integrable condition at infinity give the unique solution
$$
g(r)=\frac2{11}\left(r^{-9}\int_0^r t^{10}s(t)\,dt
                     +r^2\int_r^\infty t^{-1}s(t)\,dt\right).
\tag{13}
$$
This follows by variation of constants, or by differentiating and checking the derivative jump. The tail of the first integral is $O_\epsilon(r^{-3+\epsilon})$ by (11) and shell Cauchy–Schwarz, and that of the second is $O_\epsilon(r^{-14+\epsilon})$. Thus
$$
g(r)=a r^{-9}+O_\epsilon(r^{-12+\epsilon}),\qquad
a=\frac2{11}\int_0^\infty t^{10}s(t)\,dt,\qquad
|a|^2=\frac{4|\eta_0|^2}{121\alpha^2}=1890\sqrt2 .
\tag{14}
$$

## 5. Returning to the entire zero state

On each large shell
$$
\|\phi-JJ^*\phi\|_R\le C R^{-3/2}\|\phi\|_{R,+}.
\tag{15}
$$
To see this use an invariant smooth tube cutoff equal to one on the support of the normal cutoff for $J$, and a cutoff in $r$ equal to one on the shell. The charge norm on the localized state is at most $C R^{-1}\|\phi\|_{R,+}$ by the product rule and $Q\phi=0$. The [complementary bound (1)](BFSS-Uniform-Projection.md#theorem-1-uniform-projection) gives $O(R^{-3/2})$ times that enlarged mass norm for the difference from the projected state. Replacing the fiber projection there by $JJ^*$ costs $O(e^{-c R^3})$ in operator norm by the Gaussian cutoff. On the remaining region away from the commuting locus use a cutoff with the same derivative bound and the quartic lower bound $cR^4$ for the form there, giving $C R^{-3}\|\phi\|_{R,+}$. This proves (15) on the entire shell.

Combine (11), (14) and (15). The error in (1) is first $O_\epsilon(R^{-6+\epsilon})$, since the pointwise remainder of (14) costs $O_\epsilon(R^{-15/2+\epsilon})$ in shell norm. This already gives $\|\phi\|_{R,+}=O(R^{-9/2})$. Inserting this in (11) and (15) proves (1) without $\epsilon$. Comparability of $r$ and $|X|$ permits either convention for enlarged shells.

The squared norm of the leading wave on $r>R$ is $|a|^2 R^{-9}/9$ up to exponentially small cutoff errors. In this leading norm one can replace $r>R$ by $|X|>R$ with error $O(R^{-12})$: in the tube $|X|^2=r^2+|Y_{\rm nor}|^2$, and when $r<R<|X|$ one has $r\asymp R$ and $R-r\le C |t_{\rm nor}|^2/R^2$ for $t_{\rm nor}=\sqrt r\,Y_{\rm nor}$. Integrate the squared Gaussian over this interval in $r$ and use its second moment. The cross term with the error in (1) is $O(R^{-21/2})$ after dyadic summation. This proves the probability in (2). Integrating the resulting tail law against $9R^8\,dR$, including the bounded endpoint subtraction for the truncated moment, proves its second assertion. $\square$
