# The gravitational phase at fixed speed in two-body BFSS scattering

The exact relative SU(2) collision operator has a nonzero large-impact phase at fixed nonzero speed. The coefficient holds in the physical spin space, with a norm estimate on all outgoing channels. We first isolate an integral of an unknown fourth-order differential symbol. A second family of packets determines that integral from the [independent fast calculation](BFSS-Impact-Scattering.md#theorem-1-the-leading-phase-in-a-joint-limit).

## 1. Result at fixed momentum distribution

Use the [free relative Fourier representation](BFSS-Supersymmetric-Scattering.md#1-free-particles-and-the-result) before the momentum-dependent spin rotation. Write $\mathbb S_2=W_+^*W_-$ and $\omega=\sqrt2$. Fix a unit impact direction $e$ and let $\varphi\in C_c^\infty(\mathbb R^9;\mathcal S)$ have support disjoint from the entire line $\mathbb R e$. In momentum coordinates put
$$
F_b(\varphi)(p)=2^{-1/2}\left(e^{-ib e\cdot p}\varphi(p)
                    +e^{ib e\cdot p}\Pi\varphi(-p)\right),\qquad
d_e(p)=\sqrt{1-(e\cdot\widehat p)^2}.
$$

### Theorem 1. A fixed-speed phase with a norm remainder

As $b\to\infty$,
$$
\boxed{\displaystyle
\left\|\mathbb S_2 F_b(\varphi)
   - F_b\left(\exp\left\{\frac{i |p|^3}{\omega^3 b^6 d_e(p)^6}\right\}\varphi\right)
\right\|\le C_\varphi b^{-7}.}
\tag{1}
$$
In particular the limit of $b^6\|(\mathbb S_2-1) F_b(\varphi)\|$ is
$\||p|^3\varphi/(\omega^3 d_e(p)^6)\|$. The two lobes become orthogonal in the limit by Fourier decay. The speed and impact parameter for the **difference of the two matrix eigenvalues** along the corresponding straight line are $v=\omega |p|$ and $B=\omega b d_e(p)$. The phase in (1) is
$$
\frac{v^3}{B^6}
 =\int_{-\infty}^{\infty}\frac{15}{16}
             \frac{v^4}{(B^2+v^2 t^2)^{7/2}}\,dt .
\tag{2}
$$
Thus the coefficient is fixed as a line integral. Local changes of the exterior effective Hamiltonian by free commutators can leave this answer unchanged.

## 2. Uniform packets and an unknown line integral

We prove a stronger estimate allowing both velocity and momentum spread to vary. Let $P$ set the momentum scale, $\nu$ the width and $d$ the dimensionless central momentum. Replace the positive lobe above by
$$
g(p)=e^{-ib e\cdot p}\nu^{-9/2}\varphi(k),\qquad
 k=(p-Pd)/\nu,\qquad w=p/P=d+(\nu/P)k .
$$
Include the reflected lobe as before and write the result as $F(\varphi)$. For fixed $\delta>0$, assume
$$
0<\nu\le P,\qquad b\nu\ge b^\delta,\qquad
\xi=P/b^2\le1,\qquad |w|\le C,\quad
|e+s w|\ge c(1+|s|)\quad(s\in\mathbb R)
\tag{3}
$$
on the support, with $c>0$. Constants below can depend on these bounds, on $\delta$ and on a fixed compact support and finitely many seminorms of the envelope. The parameter $\xi$ differs from the adiabatic parameter of the joint-limit theorem by $\omega$.

Let $v_4(x,w)$ be the order-four symbol of $V$ in [the exterior charge theorem](BFSS-Exterior-Charges.md#theorem-1-the-first-possible-exterior-force), using $-i\nabla$ for momentum. This matrix is homogeneous of degrees $-7,4$ in $x,w$ respectively. Define
$$
M_e(w)=\int_{\mathbb R}v_4(e+s w,w)\,ds .
\tag{4}
$$
We will prove
$$
\|\mathbb S_2 F(\varphi)-F(\varphi)+i\xi^3 F(M_e(w)\varphi)\|
 \le C_\varphi \xi^3\big((b\nu)^{-1}+\xi\big).
\tag{5}
$$
The expression $F(M_e(w)\varphi)$ means that the envelope is multiplied at $k$ by the matrix evaluated at $w=d+(\nu/P)k$, before reflection. The integral is smooth on compact subsets of the nonparallel velocities. All derivatives of the integrand with respect to $w$ satisfy the same integrable decay there, since a derivative on the first argument gives $O(|s|/|e+s w|)$ relative to the homogeneous bound.

## 3. Localization for the full time axis

Put $s=Pt/b$, $L=b(1+|s|)$ and $f_t=e^{-ith}F(\varphi)$. We freely identify position and Fourier variables by the unitary transform. For any fixed $\beta\ge0$, $l\ge0$,
$$
\|\langle r\rangle^{-\beta}\nabla^l f_t\|
       \le C_{\varphi,\beta,l} P^l L^{-\beta}.
\tag{6}
$$
In fact the free wave in $c$ is localized where $r$ is between two fixed positive multiples of $L$. To see this, for the positive lobe the derivative of the Fourier phase in $k$ is $\nu(c-b e-tp)$. Off that annulus its length is at least $c_1\nu(L+|c|)$, whereas the second derivative is $O(\nu^2|t|)=O(\nu L)$ and the higher derivatives vanish. Integrating by parts gives a pointwise bound $C_N P^l\nu^{9/2}(1+\nu(L+|c|))^{-N}$ there. By (3), $\nu L\ge L^{\min(\delta,1)}$ for $b\ge1$. Thus the exterior-of-annulus norm gains any fixed power of $L^{-1}$. Reflection gives the same estimate. On the annulus use Plancherel.

For the cutoff extension $V_c$ we need the more precise formula
$$
\left\| V_c f_t-\frac{P^4}{b^7}e^{-ith}
              F\big(v_4(e+s w,w)\varphi\big)\right\|
       \le C_\varphi P^4 L^{-7}(\nu L)^{-1}.
\tag{7}
$$
Coefficients through order three obey (7) directly by (6) since $P L\ge\nu L\ge1$ and the weight is eleven. In the fourth-order term rescale $y=c/L$ and multiply each homogeneous coefficient in $y$ by a fixed compact annular cutoff equal to one on all the paths $y=(b e+tp)/L$ and on the annulus of (6). The replacement costs every inverse power by the off-annulus estimate. For such a cut smooth coefficient, Fourier invert in $y$. In the interaction picture the multiplier $\exp(i q\cdot c/L)$ acts in momentum by
$$
\widehat g(p)\longmapsto
e^{it q\cdot p/L-it |q|^2/(2L^2)}\widehat g(p-q/L)
$$
where $\widehat g$ here denotes the momentum input. Translating the impact modulation gives $e^{ib e\cdot q/L}$. Replacing the translated differentiated envelope by its value at $k$ costs $C_\varphi P^4 |q|/(\nu L)$ in norm, since the envelope with its momentum polynomial divided by $P^4$ has bounded first derivatives in $k$. The extra quadratic phase costs at most $C |q|^2/(P L)$. Integrate against the rapidly decreasing Fourier transform. Evaluating the cut coefficient at $(be+tp)/L$ and restoring the homogeneity gives (7). Rotation by the exchange rule gives the second lobe.

## 4. Returning to the physical dynamics

Use $I,J,R$ from [the exterior estimate (1)–(2)](BFSS-Exterior-Charges.md#theorem-1-the-first-possible-exterior-force). From (6),
$$
\begin{split}
\int_{\mathbb R}\|R f_t\|\,dt
 &\le C_\varphi\sum_{l=0}^6 P^{l-1} b^{1-\beta_l}
 \le C_\varphi\xi^3(b^{-3/2}+\xi),\\
\sup_t \|(I-J) f_t\| &\le C_\varphi (b^{-3/2}+\xi).
\end{split}
\tag{8}
$$
Indeed for $l\le4$ the ratio in the first inequality to $\xi^3$ is $b^{-3/2}(bP)^{l-4}$, and for $l=5,6$ it is $\xi,\xi^2$. Also $b^{-3/2}\le ((b\nu)^{-1}+\xi)/2$ by $\nu\le P$. The lifted difference tends to zero at either temporal end, so $I$ and $J$ give the same wave operators on these packets. By (6) and the coefficient bounds $\int\|V_c f_t\|\,dt\le C_\varphi \xi^3$. Differentiation of $e^{itH}I e^{-ith}$ on the Schwartz packet and integration to the outgoing end give
$$
\sup_t\|(e^{itH}J e^{-ith}-W_+)F(\varphi)\|
                 \le C_\varphi(b^{-3/2}+\xi+\xi^3).
\tag{9}
$$
The constants can be taken linear in a sum of envelope seminorms. In particular for the envelope in (7) they gain $(1+|s|)^{-7}$, uniformly in $b,P,\nu$.

Now use the exact identity
$$
(W_--W_+)F(\varphi)=-i\int_{\mathbb R}
                   e^{itH}(J V_c f_t+R f_t)\,dt .
$$
Apply (7) to the first term, followed by (9) at each time with the corresponding envelope. Since $dt=(b/P)\,ds$, the leading term is $-i\xi^3 W_+F(M_e(w)\varphi)$. The two replacement errors and the remainder in (8) are bounded by the right hand side of (5), using boundedness of $J$ and the integrable majorant above. Apply $W_+^*$ and use its isometry relation. This proves (5).

## 5. Matching determines the symbol integral

For every unit $d\perp e$, take $P=b^{15/8}$, $\nu=1$ and any normalized scalar smooth compact momentum envelope times a fixed unit spinor $a$. These data satisfy (3) and $w\to d$ uniformly. The positive and negative momentum supports are disjoint for large $b$. By [the joint-limit theorem](BFSS-Impact-Scattering.md#theorem-1-the-leading-phase-in-a-joint-limit),
$$
\mathbb S_2 F(\varphi)=F(\varphi)+ i\,\xi^3\omega^{-3} F(\varphi)+o(\xi^3).
$$
The modulation convention agrees since $d\perp e$. Divide the difference with (5) by $\xi^3$ and let $b\to\infty$. Smoothness and the disjoint supports give $(M_e(d)+\omega^{-3}1)a=0$. This holds for every spinor.

For any nonparallel $w$ translate the line parameter to remove the component of $e$ along $w$, and rescale distance by $d_e(w)$ and speed by $|w|$. The two homogeneities in (4) give
$$
\boxed{\displaystyle M_e(w)=-\frac{|w|^3}{\omega^3 d_e(w)^6}\,1 .}
\tag{10}
$$
In particular (5) holds with this explicit answer throughout (3). Replacing $1-i\xi^3 M_e(w)$ by its exponential makes an error $O_\varphi(\xi^6)$, absorbed in (5). Take $P=\nu=1,d=0$ to obtain (1). Finally $\int(1+s^2)^{-7/2}\,ds=16/15$ on the real line, giving (2). $\square$

[Checks](checks/check_bfss_fixed_speed.py) cover the coefficient, arbitrary incidence directions, changes by total derivatives and the uniform scale inequalities. The proof requires positive distance from head-on rays in the scaled variables. It leaves open collisions reaching the core, spin corrections beyond the displayed precision, and the inference of spacetime dynamics from matrix scattering.
