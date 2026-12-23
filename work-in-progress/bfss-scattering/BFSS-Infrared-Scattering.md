# The infrared scattering limit of BFSS matrices

At every fixed finite matrix size we obtain a quantitative statement about physical incoming and outgoing states. It compares them directly, so it controls even a transition into a component for which no asymptotic identification has been supplied.

## 1. Result

For the [massless relative operator](BFSS-Cluster-Thresholds.md#1-operator-and-channels), sum over all unordered proper cluster partitions. Take the unit zero state of each block, including the vacuum for a singleton. Put
$$
\mathscr K_0=\bigoplus_\pi L^2(Z_\pi;\mathcal S_\pi)^{\mathfrak P_\pi},\qquad
H_0=\bigoplus_\pi-\tfrac12\Delta_{Z_\pi}.
$$
Let $W_\pm^0$ be the [many-cluster wave operators](BFSS-Cluster-Wave-Operators.md#theorem-1-scattering-states) restricted to these channels, using the same fast section on both time ends. They are isometries. For $\rho\ge1$ define the unitary dilation on each summand of dimension $m=\dim Z_\pi$ by
$$
(U_\rho f)(c)=\rho^{-m/2} f(c/\rho).
$$
This divides all center momenta by $\rho$ and energies by $\rho^2$.

### Theorem 1. Low relative velocities

For each fixed $f$ with smooth compactly supported center Fourier amplitudes,
$$
\boxed{\qquad
\|(W_+^0-W_-^0)U_\rho f\|\le C_f\,\rho^{-2}.
\qquad}
\tag{1}
$$
The momentum supports may meet the velocity coincidence sets and the origin. For all $f\in\mathscr K_0$ the difference tends to zero in norm. Consequently
$$
\operatorname*{s-lim}_{\rho\to\infty}
 U_\rho^*(W_+^0)^*W_-^0 U_\rho=\mathbf1_{\mathscr K_0}.
\tag{2}
$$
For a unit packet in (1) supported in one partition $\pi$, the outgoing probability outside that partition's entire zero-cluster range is at most $C_f^2\rho^{-4}$. Even the probability outside the **one ray** spanned by $W_+^0 U_\rho f$ has this bound. This includes rearrangement and any missing continuous component, without assuming asymptotic completeness at $N>2$.

The assertion is a strong packet limit with a rate on the displayed dense class. We do not assert an operator norm rate on an energy shell or a sharp leading scattering coefficient.

## 2. The free estimate through all coincidences

Work on one partition. Write $h=-\Delta_{Z_\pi}/2$, $D^2=h$ for the corresponding free charge, and $g_s=e^{-ish}f$. For any $0<a<9/2$ and every fixed derivative order $j$,
$$
\|\langle d\rangle^{-a}\nabla_c^j U_\rho g_s\|
  \le C_{f,j,a}\rho^{-a-j}(1+|s|)^{-a},
\tag{3}
$$
where $d=(\sum_{i<k}|c_i-c_k|^{-2})^{-1/2}$ as in [the unequal separation theorem](BFSS-Unequal-Separations.md#theorem-1-third-order-decay-in-the-minimum-separation). The same holds on replacing $f$ by $Df$.

Indeed after dilation it suffices to bound each pair weight $|c_i-c_k|^{-a}$ separately, using the finite number of pairs. Choose orthonormal Jacobi coordinates $(x,y)$ with $x\in\mathbb R^9$ a fixed multiple of this difference. The free propagator in $y$ is unitary at every $x$ after factoring the evolution. For $|s|\ge1$ the free integral kernel in $x$ gives
$$
\|\nabla^j g_s\|_{L_x^\infty L_y^2}\le C_{f,j}|s|^{-9/2}
$$
by the $L_x^1L_y^2$ norm of the initial derivative. For bounded $s$ this norm on the left is bounded using the partial Fourier integral. On $|x|\le 1+|s|$ the weighted squared integral therefore costs at most
$$
C(1+|s|)^{-9}\int_0^{1+|s|} r^{8-2a}\,dr
   \le C_a(1+|s|)^{-2a}.
$$
Outside this ball use the ordinary conserved derivative norm. This proves (3). The restriction is the dimension of a **single relative pair**, however many other coordinates there are.

## 3. Comparing the two time ends

Use a fixed charge and the [lift $I$ with third-order error](BFSS-Unequal-Separations.md#7-eliminating-the-fast-output). In scaled time put
$$
A=\rho Q_v,\qquad B=\rho D,\qquad
F_s=U_\rho g_s=e^{-is B^2}U_\rho f,\qquad BF_s=U_\rho e^{-ish}Df .
$$
Here $A^2=\rho^2 H_N$. The lift acts directly from the center space. By (1) of the lift theorem and (3) with $a=3$,
$$
\|(A I-I B)F_s\|+\|(A I-I B)B F_s\|
   \le C_f\rho^{-2}(1+|s|)^{-3}.
\tag{4}
$$
The second estimate of the lift theorem and (3) with $a=1$ imply
$$
\lim_{s\to\pm\infty}e^{is A^2} I F_s=W_\pm^0 U_\rho f
\tag{5}
$$
by definition of the wave operators on this summand. For each $\rho$ the physical time is $\rho^2 s$. The allowed tubular cutoff is complete on all compact separated velocity patches as used in [the identification argument](BFSS-Cluster-Wave-Operators.md#4-summing-the-comparisons).

Take $M<\infty$ larger than the maximum free energy on the original momentum support. By exact energy intertwining, **both limits in (5)** belong to $\operatorname{ran}\mathbf1_{[0,M]}(A^2)$. Test the derivative of the left side against a unit vector in this spectral space. As a form identity
$$
A^2 I-I B^2=A(A I-I B)+(A I-I B)B .
$$
Move the first $A$ to the evolved test at cost $\sqrt M$. This bounds the derivative of the pairing by $(1+\sqrt M)$ times the right side of (4). The differentiation is valid since $I$ is bounded from the stated Sobolev space, the packet is differentiable there, and the test lies in the bounded spectral interval. Integrate over the whole real line and use (5). Taking the supremum over the spectral space loses no part of the difference because both limits already lie in it. This proves (1) without a high-energy truncation error.

Sum over finitely many partitions and extend convergence by density and the isometry bounds. Apply $(W_+^0)^*$ to the difference to obtain (2). Orthogonal projection onto the complement of the outgoing packet annihilates the second comparison vector, so the squared norm there is bounded by the square of (1). This finishes the proof. $\square$

## 4. A consequence for the two-body phases

In the two-body problem use the [exact spin untwisting and even harmonic reduction](BFSS-Supersymmetric-Scattering.md#theorem-1-one-phase-per-even-orbital-harmonic). If $\sigma_{2l}(k)$ is any of its scalar phases, then for each fixed $l$ and $0<a<b<\infty$,
$$
\int_a^b |\sigma_{2l}(\kappa/\rho)-1|^2\,d\kappa
                 \le C_{l,a,b}\rho^{-4}.
\tag{6}
$$
Indeed choose in untwisted radial momentum a unit harmonic times a unit spinor and a smooth radial cutoff equal to one on $[a,b]$, supported strictly inside $(0,\infty)$. This gives a smooth compact Fourier amplitude in the original center variables. The untwisting depends only on direction and the radial measure is $dk$. Thus $U_\rho$ there acts by $g(k)\mapsto\sqrt\rho\,g(\rho k)$. Apply (1) and the isometry of the outgoing map. In particular the dyadic sum gives
$$
\int_0^\delta |\sigma_{2l}(k)-1|^2\,dk=O_l(\delta^5).
$$
These statements do not require choosing phase representatives at exceptional energies.
