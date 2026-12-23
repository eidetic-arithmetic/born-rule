# The exact asymptotic particle space of the finite matrix systems

Restoring the free trace degrees of freedom puts the [relative scattering theorem](BFSS-Completeness.md#theorem-1-all-scattering-channels) in a single Hilbert space for all longitudinal momenta. The massless particles have precisely the light-front supergraviton polarizations. There are additional massive particles. We identify the unitary collision operator on the resulting Fock space and show how to detect the block masses by measurements of the original matrices.

## 1. Adding the trace modes

Use longitudinal momentum units in which $P^+=N$ and $2P^+P^--|P|^2$ is the mass squared. The trace coordinate of the full Hermitian matrices is $x=\operatorname{Tr}X/N\in\mathbb R^9$. Its metric is $N|dx|^2$, and $p=-i\nabla_x$. With the constant measure factor absorbed unitarily, the full physical sector is
$$
\widehat{\mathcal H}_N=L^2(\mathbb R^9,dx;\mathcal S)\widehat\otimes\mathcal H_N,
\qquad
P^-= \widehat H_N=\frac{|p|^2}{2N}+H_N,\qquad P=p.
$$
Here $\mathcal H_N$ is relative, $\mathcal S$ is the [one-color Clifford module](BFSS-Open-Channels.md#6-finite-representation-rule), the tensor product is graded and $H_1=0$ on $\mathbb C$. This is the exact trace split: the trace commutes with every traceless matrix, so no bracket term uses it and its fermions are free. We add a one-dimensional vacuum of charge zero.

Let $\mathcal P_n$ be the relative pure point space, including the unit zero state for every $n$. Put
$$
\mathfrak h_n=L^2(\mathbb R^9,dx;\mathcal S)\widehat\otimes\mathcal P_n,
\qquad
\mathfrak h=\bigoplus_{n\ge1}\mathfrak h_n,\qquad
\mathcal F=\bigoplus_{k\ge0}\operatorname{Sym}_{\rm gr}^{\,k}\mathfrak h .
$$
Graded symmetry exchanges any two homogeneous vectors with the product-of-parities sign $(-1)^{F_iF_j}$. Use ordinary Hilbert norms on the invariant tensor subspaces. The one-particle energy on the copy at internal eigenvalue $E$ is
$$
p^-=\frac{|p|^2}{2n}+E,\qquad p^+=n,\qquad
m^2=2n E .
\tag{1}
$$
On $\mathcal F$ take the additive momentum and energy operators. The spaces of particles are defined by normalizability in the relative coordinates. No assertion of stability under changes of Hamiltonian is needed.

### Theorem 1. Fock representation and collision operator

For each sign there is a unitary
$$
\widehat W_\pm:\mathcal F\ \longrightarrow\
 \mathbb C\Omega\ \oplus\ \bigoplus_{N\ge1}\widehat{\mathcal H}_N
\tag{2}
$$
intertwining the momenta, energy, rotations, grading, transverse Galilean boosts at time zero, and the 32 charges in Section 3. On the one-particle subspace it is the same natural inclusion for both signs. Thus $\mathbb S=\widehat W_+^*\widehat W_-$ is unitary, fixes the vacuum and every one-particle vector, and commutes with those symmetries. Particle number in $\mathcal F$ and total longitudinal momentum $P^+$ are different operators.

At every $p^+=n$ the massless one-particle spin space is
$$
\mathcal S^{\rm even}=\operatorname{Sym}^2_0(\mathbb C^9)\oplus\Lambda^3\mathbb C^9,
\qquad
\mathcal S^{\rm odd}=\ker\big(\gamma:\mathbb C^9\otimes\mathbb C^{16}
                                        \to\mathbb C^{16}\big).
\tag{3}
$$
These are the $44$, $84$ and $128$ of the light-front massless multiplet. At $p^+=2$ there are infinitely many positive mass levels tending to infinity, each with finite spin multiplicity. A Fock construction with only (3) misses these states and, starting at $P^+=3$, also misses scattering channels.

## 2. Proof of the factorization

Fix total momentum $N$. The invariant tensor powers split by the unordered lists of momentum labels $(n_1,\ldots,n_k)$ summing to $N$, including the one-block list. Restrict an invariant tensor to one ordered representative, multiplying by the square root of the number $k!/|\mathfrak P_\pi|$ of distinct label orderings. This is unitary onto the subspace invariant under the remaining equal-size permutations. The transformation of the spatial coordinates is
$$
x=\frac{\sum n_a x_a}{N},\qquad c_a=x_a-x,\qquad
\sum n_a|dx_a|^2=N|dx|^2+\sum n_a|dc_a|^2 .
\tag{4}
$$
In Lebesgue measure $\prod_a dx_a=(N/\prod_a n_a)^{9/2}\,dx\,dZ_\pi$ where $dZ_\pi$ is Euclidean volume in the indicated relative metric. Use the square root Jacobian and, if using divided quotient measure on labeled centers, the factor $\sqrt{|\mathfrak P_\pi|}$. This identifies the kinetic energies with $|p|^2/(2N)-\Delta_{Z_\pi}/2$.

Do the same orthogonal change on the $16k$ real center generators with color coefficients $\sqrt{n_a/N}$ in the total trace direction. In the common exterior polarization this gives an honest exterior action of the orthogonal color change and the corresponding factorization of Clifford modules. A permutation fixes the total direction and acts on the relative module by exactly the exchange convention of [the cluster theorem](BFSS-Cluster-Thresholds.md#1-operator-and-channels). Reordering the remaining spin and internal factors uses graded tensor signs, so the total trace spin is unaffected. The even fast line carries no further permutation character by [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), §4.2.

After extracting the common trace space the remaining $N$-sector is therefore exactly
$$
\mathcal P_N\ \oplus\ \bigoplus_{\pi\ {\rm proper}}\mathcal K_\pi^{\rm p}.
$$
Take the identity inclusion on the first summand and the [complete relative wave operators](BFSS-Completeness.md#theorem-1-all-scattering-channels) on the others. This proves (2), energy and rotation intertwining. The same proof shows that in total momentum $N$ the collision operator factors as the identity on total trace position and spin, tensor the relative operator that fixes $\mathcal P_N$ and acts by $S_N$ on the other summands. This gives transverse boost covariance immediately.

For (3) use the [Clifford calculation](BFSS-Open-Channels.md#6-finite-representation-rule) and the unique even singlet zero state from OpenAI Theorem 1.1. The positive levels at size two follow from [OpenAI, *Positive eigenvalues of the relative SU(2) BFSS Hamiltonian*](https://github.com/openai/math/blob/main/preprints/Positive-eigenvalues-of-the-relative-SU-2-BFSS-Hamiltonian-October-5-2026/positive-eigenvalues-relative-su2-bfss.pdf), Theorem 1.1, and finite multiplicity from [the spectral-type theorem](BFSS-Spectral-Type.md#theorem-1-spectral-decomposition). On a positive internal energy eigenspace the normalized internal charges supply a second factor of $\mathcal S$ by the [Clifford factorization](BFSS-Supersymmetric-Scattering.md#2-charges-on-the-physical-space), valid by the same matrix-unit proof at each size. Thus each finite-dimensional massive one-particle spin space has dimension divisible by $256^2=65536$. This counts polarizations at fixed momentum.

## 3. The 32 charges

Use real symmetric spatial gammas, $\gamma(p)=\sum p_i\gamma^i$, and $\{\theta(v),\theta(w)\}=\langle v,w\rangle I$ on $\mathcal S$. On one particle define the kinematic and dynamical charges by
$$
q(v)=\sqrt{2n}\,\theta(v),\qquad
\mathcal Q(v)=n^{-1/2}\theta(\gamma(p)v)+Q_{n,v}
\tag{5}
$$
in graded notation, so the internal charge includes the preceding parity on an ordinary tensor realization. On the full physical $N$ sector use the same formula with $n=N$ and the full relative charge. Add charges on $\mathcal F$ by the graded sum. On a dense domain of finite momentum-label sums with bounded spectral supports the graded Clifford identities give
$$
\begin{split}
\{q(v),q(w)\}&=2P^+\langle v,w\rangle,\qquad
\{\mathcal Q(v),\mathcal Q(w)\}=2P^-\langle v,w\rangle,\\
\{q(v),\mathcal Q(w)\}&=\sqrt2\,\langle v,\gamma(P)w\rangle.
\end{split}
\tag{6}
$$
The right sides are additive because distinct odd factors anticommute. The first line also gives the closed charge domains by spectral truncation. The Jacobi transformation in (4) takes the sum of the kinematic charges into the total trace term and the sum of the dynamical charges into the total trace dynamical term plus the graded relative slow charge. [Charge intertwining](BFSS-Completeness.md#3-isometry-and-charge-action) proves (6) is respected by both unitaries, on the indicated domains.

For a transverse boost $a$ use $(B_a\psi)(p)=\psi(p-na)$ on each one-particle momentum wave. Then
$$
B_a^* P B_a=P+P^+ a,\quad
B_a^*P^- B_a=P^-+a\cdot P+\tfrac12P^+|a|^2,\quad
B_a^*\mathcal Q(v)B_a=\mathcal Q(v)+2^{-1/2}q(\gamma(a)v).
$$
This is the light-front superalgebra with transverse boosts and rotations. A continuous longitudinal boost sending $P^+$ to $e^s P^+$ for every real $s$ is impossible here: the spectrum $\{0,1,2,\ldots\}$ would have to be invariant under every such scaling. This is a precise distinction between the finite momentum unit and the Lorentz symmetry one would need in a continuum theory.

## 4. Detecting particles using scaled matrices

For any bounded continuous gauge-invariant scalar function $F$ of the full nine Hermitian matrices at size $N$ the following limit exists on the entire physical sector:
$$
\operatorname*{s-lim}_{t\to\pm\infty}
e^{it\widehat H_N} F(X/t)e^{-it\widehat H_N}
     =\widehat W_\pm M_{F,\rm vel}\widehat W_\pm^*.
\tag{7}
$$
On a Fock momentum tuple the right-hand multiplier evaluates $F$ on the commuting diagonal tuple whose joint eigenvalue vectors are $p_a/n_a$, each repeated $n_a$ times. Here $t$ is signed, including in the denominator.

For proof use smooth compact center momentum packets with distinct velocities and finite internal eigenvectors. By the wave limit the physical evolution agrees in norm with the Gaussian lift of the evolved packet. Internal coordinates divided by $|t|$ tend to zero in probability by tightness, and normal coordinates do so by the oscillator estimates. The scaled centers stay in a compact region up to arbitrarily small tails. Uniform continuity there and the [free velocity calculation](BFSS-Completeness.md#2-forward-comparison-for-every-internal-eigenstate) replace $F(X/t)$ by the asserted velocity multiplier on the initial packet before its free evolution. This proves (7) after evolving back. A one-particle component satisfies the same argument using just internal tightness and free trace motion. Density, boundedness and (2) give the claim on the full space.

Since velocity coincidences of separate particles have momentum measure zero, the multiplicities of distinct joint velocities in (7) recover the unordered list of their positive integer momenta almost surely. In particular the spectral projections of the commuting algebra generated by these limits separate the different momentum partitions: bounded continuous invariant functions determine the Borel algebra of the finite-dimensional commuting quotient, and the multiplicity strata are Borel. The measurement does not resolve distinct internal energies at the same velocity. Those require further observables.

## 5. Matrix-valued two-particle partial waves

At total longitudinal momentum $N\ge2$ remove the trace factor and compress the collision operator to two particles with *zero internal energies*. This compression need not be unitary when there are other scattering channels. For the pair $(n,N-n)$ with $n\le N-n$ use relative coordinate
$$
y=\sqrt{\frac{n(N-n)}{N}}\,(x_1-x_2),
$$
so its kinetic energy is $-\Delta_y/2$. In relative momentum write $p_{\rm rel}=k\omega$. The relative charge in each pair is $k\theta(\gamma(\omega)v)$. If the two sizes coincide the wave satisfies $\psi(-y)=\Pi\psi(y)$, and for distinct sizes there is no such condition. Use the [spin rotation $L(\omega)$](BFSS-Supersymmetric-Scattering.md#5-untwisting-the-clifford-action-and-exchange) on each pair and the radial unitary factor $k^4$. Now the charge is $k\theta(v)$, and exchange in the equal pair means ordinary evenness.

For each $l\ge0$ let $D_{N,l}$ be the list of labels $1\le n<N/2$, augmented by $N/2$ when $N$ and $l$ are both even. In these coordinates the compression is
$$
\boxed{\quad
\int_{k>0}^{\oplus}\ \bigoplus_{l\ge0}
       I_{\mathcal Y_l(S^8)}\otimes I_{\mathcal S}
           \otimes A_{N,l}(k)\ dk,\qquad
 A_{N,l}(k)^* A_{N,l}(k)\le I_{\mathbb C^{D_{N,l}}}.
\quad}
\tag{8}
$$
Indeed the channel projection reduces the charges, rotations and energy. Energy decomposes the compression in $k$, the charge algebra is the full spin matrix algebra, and the remaining rotation representation consists of the distinct irreducible scalar harmonics with the stated multiplicity labels. Thus only the indicated matrices remain. At $N=2$ the nonempty blocks are the [unit scalar phases](BFSS-Supersymmetric-Scattering.md#theorem-1-one-phase-per-even-orbital-harmonic). At any size the exact probability lost from the two-massless-particle sector on an input $g$ there is the expectation of $I-A_{N,l}^* A_{N,l}$ integrated over its partial waves. This counts all other channels by unitarity of (2).

For every fixed $N,l$ and $0<a<b<\infty$ the [infrared bound](BFSS-Infrared-Scattering.md#theorem-1-low-relative-velocities) gives
$$
\int_a^b\!\left(
 \|A_{N,l}(\kappa/\rho)-I\|_{\rm HS}^2+
 \operatorname{Tr}\big(I-A_{N,l}(\kappa/\rho)^* A_{N,l}(\kappa/\rho)\big)
             \right)d\kappa=O_{N,l,a,b}(\rho^{-4}).
\tag{9}
$$
Apply that norm comparison to each basis label, a fixed unit harmonic and spinor, and a smooth radial cutoff equal to one on $[a,b]$ supported away from zero. The squared norm of the full outgoing difference splits orthogonally into its compression difference and the omitted-channel probability. Summing proves (9). No pointwise representatives of the collision matrices are needed.
