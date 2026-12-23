# The two-body fast phase along a straight trajectory

The exact tube metric of the [relative two-color Hamiltonian](BFSS-Open-Channels.md#2-a-tube-with-no-radial-cross-derivatives) gives a velocity-dependent frequency in two of its sixteen transverse bosonic modes. Dropping this term changes the order of the answer. We solve the resulting fast evolution to a controlled phase error here. The [comparison with the physical scattering operator](BFSS-Impact-Scattering.md) is a separate step.

## 1. A one-parameter fast equation

Let $s\in\mathbb R$,
$$
w=(1+s^2)^{1/2},\qquad n(s)=(e_1+s e_2)/w,\qquad
\varphi=\arctan s,\qquad \kappa=\varphi'=w^{-2}.
$$
A parallel orthonormal frame of $n(s)^\perp$ has first vector $m_1=(-s e_1+e_2)/w$ and other vectors $e_3,\ldots,e_9$. Write $y$ for two rows of eight real oscillator coordinates in this frame. Use fast real Clifford generators $\theta^1,\theta^2$ with $\{\theta^a_\alpha,\theta^b_\beta\}=\delta_{ab}\delta_{\alpha\beta}$. The fast equation at a small positive parameter $\eta$ is
$$
\begin{split}
i\eta\partial_s\Psi&=\mathcal L_\eta(s)\Psi,\\
\mathcal L_\eta(s)&=\tfrac12\!\left(-\Delta_y+w^2|y|^2+
                  3\eta^2 w^{-4}\sum_{a=1}^2 y_{a1}^2\right)
              +i\,\theta^1\gamma(e_1+s e_2)\theta^2 .
\end{split}
\tag{1}
$$
In the spin contraction the real symmetric nine-dimensional gamma matrices act on the sixteen spinor labels. Let $\chi(s)$ be the product of the normalized frequency-$w$ real Gaussian with the parallel spin ground vector for $n(s)$ in the [equivariant fast phase convention](BFSS-Cluster-Thresholds.md#3-the-two-fast-projections).

### Theorem 1. Fast transport through the encounter

For all sufficiently small $\eta$ there is a smooth normalized neutral even fast vector $\Psi_\eta(s)$ satisfying
$$
\eta^{-1}\int_{\mathbb R}
   \|(i\eta\partial_s-\mathcal L_\eta)\Psi_\eta(s)\|\,ds\le C\eta^4 .
\tag{2}
$$
For $S\ge1$,
$$
\begin{split}
\|\Psi_\eta(-S)-\chi(-S)\|&\le C\eta S^{-2},\\
\|\Psi_\eta(S)-e^{i\eta^3}\chi(S)\|&\le C\eta S^{-2}.
\end{split}
\tag{3}
$$
The estimates hold with any fixed number of scaled oscillator words in $\sqrt w\,y,\partial_y/\sqrt w$ on the norm differences and the residual. The vector itself has uniformly bounded norms of every fixed such order. Thus even the exact fast propagation from $-S$ to $S$ on the initial ground state has norm error at most $C(\eta^4+\eta S^{-2})$ relative to the phase in (3), by unitary evolution of the finite-dimensional spin and time-dependent positive oscillators. The residual statement alone suffices for the application.

## 2. Bosonic part

For one coordinate the squared frequency is $\Omega_\ell^2=w^2+\ell\eta^2 w^{-4}$, $\ell=0$ or $3$. Use the normalized Gaussian
$$
g_W(y)=\left(W/\pi\right)^{1/4}
    \exp\!\left[-\tfrac12\left(W+\frac{i\eta W'}{2W}\right)y^2\right],
$$
with dynamical energy $W/2$. Direct differentiation, including the scalar phase with derivative $-W/(2\eta)$, reduces the equation to the real identity
$$
W^2=\Omega_\ell^2-\frac{\eta^2 W''}{2W}
                        +\frac{3\eta^2 (W')^2}{4W^2}.
\tag{4}
$$
More precisely the difference of the two sides enters the residual times $y^2/2$ up to sign. Indeed for width $a=W+i\eta W'/(2W)$ the quadratic coefficient is $(a^2-\Omega_\ell^2-i\eta a')/2$ and the constant coefficient cancels.

Use $W_\ell=w+\eta^2 b_\ell+\eta^4 c_\ell$ with
$$
\begin{split}
b_\ell&=\frac{\ell}{2w^5}-\frac{w''}{4w^2}+\frac{3(w')^2}{8 w^3},\\
2w c_\ell&=-b_\ell^2-\frac{b_\ell''}{2w}+\frac{w'' b_\ell}{2w^2}
              +\frac{3w'b_\ell'}{2w^2}-\frac{3(w')^2 b_\ell}{2w^3}.
\end{split}
\tag{5}
$$
These coefficients cancel through order four. Derivatives of order $j$ of $w,b_\ell,c_\ell$ are bounded respectively by $C_j w^{1-j}, C_j w^{-3-j}, C_j w^{-7-j}$ directly from (5). Thus $W_\ell\asymp w$, and the remainder in (4) is at most $C\eta^6 w^{-10}$ by expanding the two denominators with their uniformly small relative corrections. The residual in norm is at most $C\eta^6 w^{-11}$ by the second coordinate moment. After dilation to frequency one the width differs from one by $O(\eta w^{-2})$, giving the same order for the difference of states in every fixed oscillator norm.

Use fourteen copies with $\ell=0$ and two with $\ell=3$. Their total scalar dynamical energy is $7W_0+W_3$. The two rows use identical Gaussian parameters, so this part is invariant under rotations of the real color plane.

## 3. Fermionic part

Use complex generators $(\theta^1+i\theta^2)/\sqrt2$. The spin operator in (1) is the exterior sum of the one-particle matrix $\gamma(e_1)+s\gamma(e_2)$, since its trace vanishes. The ground line fills its eight negative levels. In this occupation sector the fast color charge is zero. Choose an orthonormal basis of the positive eigenspace of $\gamma(e_1)$ and pair each basis vector with its image under $\gamma(e_2)$. This gives eight identical two-dimensional problems
$$
\sigma_3+s\sigma_1
 =w U_0\sigma_3 U_0^*,\qquad
U_0=e^{-i\varphi\sigma_2/2}
$$
in the ordinary Pauli convention. In the rotating frame the equation uses $w\sigma_3-\eta\kappa\sigma_2/2$. The negative vector transported by $U_0$ has zero Berry form and its filled product agrees with the parallel spin section after a fixed phase choice at $s=0$.

For explicit error control set $a_0=w$, $d_0=-\eta\kappa/2$. At each stage rotate $a_j\sigma_3+d_j\sigma_\perp$ to the diagonal by the Pauli rotation through angle $\arctan(d_j/a_j)$ about the perpendicular transverse axis, with sign chosen to diagonalize. In this new frame the diagonal coefficient and the magnitude of the remaining transverse term are
$$
a_{j+1}=(a_j^2+d_j^2)^{1/2},\qquad
|d_{j+1}|=\frac{\eta}{2}\left|\frac{d}{ds}\arctan(d_j/a_j)\right|.
\tag{6}
$$
The signed $d_{j+1}$ is the displayed derivative times a fixed signed factor $\pm\eta/2$, so it is smooth through zero. The axes alternate and no identity or diagonal term comes from the derivative of these single-axis rotations.

After four such rotations $d_4=O(\eta^5 w^{-6})$. In detail $d_j^{(m)}=O_m(\eta^{j+1} w^{-2-2j-m})$ for $0\le j\le4$ by (6) and $a_j\asymp w$ with differentiated bounds $O_m(w^{1-m})$. Each rotation differs from the identity by at most $C\eta^{j+1} w^{-3-2j}$. Using the negative basis vector in the last frame gives residual at most $|d_4|$ with dynamical energy $-a_4$. The needed energy expansion is
$$
a_4=w+\frac{\eta^2\kappa^2}{8w}
       +\eta^4\left(-\frac{\kappa^4}{128w^3}
                  +\frac{((\kappa/w)')^2}{32w}\right)
       +O(\eta^6 w^{-7}).
\tag{7}
$$
Indeed $a_1$ gives the first correction and the negative fourth-order term by the square root. The second rotation contributes $d_1^2/(2a_1)$ whose fourth-order term is the differentiated square. By (6) the further changes are of sixth order or smaller with the stated decay. We may use just the displayed polynomial in (7), denoted $a_{\rm pol}$, as the dynamical coefficient and include its error in the residual. Take the exterior product of the eight corrected negative vectors, each in its own two-plane, with total energy $-8a_{\rm pol}$. Its norm is one and its distance from the parallel ground vector is $O(\eta w^{-3})$.

## 4. The cancellation and the integral

Multiply the corrected tensor product by the single scalar phase
$$
\exp\left[-\frac i\eta\int_{-\infty}^s
            (7 W_0+ W_3-8a_{\rm pol})(u)\,du\right].
\tag{8}
$$
Only the combined integrand is integrated from infinity. The order-zero energies cancel exactly. Equations (5) and (7) give the integrand $\eta^2 C_2+\eta^4 C_4$ with
$$
C_2=\frac{3(2s^2-1)}{2w^5}=-\frac32(s/w^3)',\qquad
C_4=\frac{-297s^4+399s^2-51}{16w^{11}} .
\tag{9}
$$
Thus $\int_{\mathbb R} C_2=0$. To integrate $C_4$ use the substitution $s=\tan\theta$ or
$$
\int_{-\infty}^{\infty}s^{2j}(1+s^2)^{-11/2}\,ds
       =\frac{\Gamma(j+1/2)\Gamma(5-j)}{\Gamma(11/2)}
                  \qquad(0\le j\le2).
$$
The result is **$-1$**, giving the phase $+\eta^3$ at the outgoing end. At either finite endpoint the missing tails in phase are $O(\eta S^{-2}+\eta^3 S^{-6})$. Together with the state estimates in Sections 2–3 this proves (3). Summing the integrable residuals and dividing by $\eta$ proves (2). The scaled oscillator bounds follow by differentiation of the Gaussians, whose normalized widths stay in a fixed compact subset of the right half-plane. The spin part has even fast parity by continuity from the ground line. $\square$

## 5. Finite checks

[The phase check](checks/check_bfss_phase.py) differentiates the polynomial numerators over powers of $w$ and integrates (9) with rational arithmetic. It also integrates the original complex Riccati equations for the two boson widths and the two-level Schrödinger equation numerically, with the instantaneous negative spin vectors at $s=\pm4$. For the leading corrected Gaussian endpoints it uses width $w+i\eta w'/(2w)$. Removing the explicit $C_2$ contribution and dividing the argument by $\eta^3$ gives approximately $1.00323$ at $\eta=0.2$ and $0.99968$ at $\eta=0.125$, against the fourth-order finite-interval value $0.99890$.

The check also uses real instantaneous Gaussian endpoints. The phase of one overlap with the corrected Gaussian contains $-\eta w'/(8w^2)$ to leading order, by the normalized Gaussian integral. At opposite endpoints the conjugation and the sign of $w'$ both reverse, so the sixteen real modes and two overlaps give $-4\eta S/w(S)^3$. Subtracting this too gives approximately $1.01088$ at $\eta=0.125$, $S=4$. At fixed $S$ these tests include higher-order and endpoint effects. The [full scattering proof](BFSS-Impact-Scattering.md#5-matching-choice-of-scales-and-sign) instead chooses $S$ growing fast enough that even the uncorrected endpoint errors in norm are $o(\eta^3)$.
