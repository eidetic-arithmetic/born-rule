# An Einstein four-graviton amplitude inside the two-body matrix scattering theorem

This note compares two independently normalized calculations. On the matrix side we use the [operator-norm threshold theorem](BFSS-Threshold-Amplitude.md#theorem-1-the-threshold-collision-operator). On the gravity side we calculate a circularly polarized Einstein tree using a two-direction metric reduction. In a common transverse plane the chosen graviton pair is fixed by the matrix spin transport. This lets one do the comparison without summing over polarizations or using a spin-averaged potential.

## 1. What is compared

Use the mostly plus metric, $p^2=-2p^+p^-+|p_\perp|^2$, and write $s=-(p_1+p_2)^2$, $t=-(p_1-p_3)^2$, $u=-(p_1-p_4)^2$. All particles are on the future null cone, $1,2$ incoming, $3,4$ outgoing. The eleven-dimensional Einstein action and the reduced matrix units are
$$
S_{\rm EH}=\frac{1}{2\kappa_{11}^2}\int\sqrt{-g}\,R\,d^{11}x,\qquad
p_i^+=1,\quad p_1^\perp=-p_2^\perp=\frac{k}{\sqrt2} n,\quad
p_3^\perp=-p_4^\perp=\frac{k}{\sqrt2} n',\quad n,n'\in S^8.
\tag{1}
$$
We distinguish the positive matrix momentum length $k$ from the gravitational coupling. The unit of longitudinal momentum is fixed. Thus, writing $x=n\cdot n'$,
$$
s=2k^2,\qquad t=-k^2(1-x),\qquad u=-k^2(1+x).
$$

### Theorem 1. Matching with absolute normalization

For $|x|<1$ choose any two orthonormal transverse directions perpendicular to both $n,n'$, and let $h$ be the unit graviton with polarization
$$
h=z\otimes z,\qquad z=(e_a+i e_b)/\sqrt2
$$
in that plane. The ordered connected tree amplitude for $h,h\to h,h$ from (1), with the identity contribution removed and the convention $S-1=i(2\pi)^{11}\delta^{11}(\sum p)\mathcal M$ in continuum covariant normalization, is
$$
\mathcal M_{hh,hh}=\kappa_{11}^2\,\frac{s^3}{tu}.
\tag{2}
$$
The unique ordered matrix on the massless polarization spaces which gives (2) and intertwines the **32 free light-front charges** of [the finite particle representation](BFSS-Particle-Space.md#3-the-32-charges) is, in the center and relative spin factors,
$$
\mathcal M=\kappa_{11}^2\,\frac{s^3}{tu}
          \left(1_{\rm cm}\otimes L(n')L(n)^*\right).
\tag{3}
$$
On the exchange space with area measure on the full relative sphere, the tree contribution given by (3), using the longitudinal discrete normalization in Section 4, is
$$
\boxed{\displaystyle
\frac{i\kappa_{11}^2 k^9}{2^{9/2}(2\pi)^9}
                \frac{1_{\rm cm}\otimes L(n')L(n)^*}{1-x^2}.}
\tag{4}
$$
At $\kappa_{11}^2=16\pi^5$ this is exactly the leading kernel of the physical matrix collision operator minus identity, with an $O_{\rm op}(k^{11})$ remainder by the threshold theorem. In conventions $2\kappa_{11}^2=(2\pi)^8 l_p^9$ this is $2\pi l_p^3=1$.

We compare the continuum tree evaluated on a momentum slice with the specified normalization of that slice. In particular (4) makes no assumption of a separate quantization of a gravitational theory on a null circle. Equation (2) uses only Einstein gravity. Equation (3) states exactly what the Ward identities add to that calculation. Any supergravity tree with these one-particle charges, charge conservation and this Einstein component must give (3).

## 2. A circularly polarized Einstein tree

All momenta and their sums have zero components along the chosen plane. Keep the nine-dimensional external metric $g_{\mu\nu}$ and a positive symmetric $2\times2$ internal metric $M$ of determinant one, independent of the two internal coordinates and with zero mixed metric. This is a consistent vacuum ansatz. In detail the only extra Christoffel symbols are
$$
\Gamma^\mu_{ab}=-\tfrac12\partial^\mu M_{ab},
\qquad
\Gamma^a_{\mu b}=\tfrac12 (M^{-1}\partial_\mu M)^a{}_b
$$
and their symmetric copies. Putting $J_\mu=M^{-1}\partial_\mu M$, the mixed Ricci tensor vanishes, the internal Ricci tensor is $-\tfrac12 M\nabla^\mu J_\mu$ and has zero $M$-trace by $\operatorname{Tr}J_\mu=0$. The external Ricci tensor is $R_{\mu\nu}(g)-\operatorname{Tr}(J_\mu J_\nu)/4$. Thus the full equations are the equations of the action density per coordinate area
$$
\frac{\sqrt{-g}}{2\kappa_{11}^2}
       \left(R(g)-\tfrac14\operatorname{Tr}J_\mu J^\mu\right).
\tag{5}
$$
In particular no omitted volume or mixed equation supplies an additional field sourced by these tree waves. One can use wave solutions order by order with these external waves and the usual inverse for the intermediate momenta. At generic kinematics all three virtual channels are off shell. The tree rules per unit spectator volume have the original coupling after restoring the spectator momentum delta, as also follows by taking plane modes in a spectator box and undoing the four external box normalizations.

Parametrize the determinant-one metric by a complex field $w$:
$$
M=\frac1{1-|w|^2}
\begin{pmatrix}
1+|w|^2+2\operatorname{Re}w&2\operatorname{Im}w\\
2\operatorname{Im}w&1+|w|^2-2\operatorname{Re}w
\end{pmatrix}.
$$
Direct multiplication gives $\operatorname{Tr}(J_\mu J^\mu)/4
=2\,\partial_\mu\bar w\,\partial^\mu w/(1-|w|^2)^2$. With $w=\kappa_{11}\varphi$ the matter term in (5) is
$$
-\sqrt{-g}\,(1-\kappa_{11}^2|\varphi|^2)^{-2}
                        \partial_\mu\bar\varphi\,\partial^\mu\varphi .
$$
Its linearized metric perturbation is $2\kappa_{11}(\bar\varphi h+\varphi\bar h)$, exactly the canonical graviton convention $g_{\rm full}=\eta+2\kappa_{11}h_{\rm can}$ with unit circular polarization. Interchanging the two complex orientations changes none of the following amplitudes.

The quartic term is $-2\kappa_{11}^2|\varphi|^2\partial\bar\varphi\cdot\partial\varphi$. With the two equal incoming polarizations and the conjugate outgoing ones, the four choices of differentiated fields give $2\kappa_{11}^2(p_1+p_2)\cdot(-p_3-p_4)=2\kappa_{11}^2 s$. The bilinear matter stress couples with coefficient $\kappa_{11}$ to the external canonical graviton. There are two exchange graphs, since the bilinear uses opposite complex fields. For the $t$ graph put
$$
T(a,c)_{\mu\nu}=a_\mu c_\nu+c_\mu a_\nu-g_{\mu\nu}(a\cdot c)
$$
at the flat background. The conserved source contraction with the de Donder numerator in dimension $D=9$ is
$$
T(p_1,p_3):T(p_2,p_4)-
\frac{\operatorname{tr}T(p_1,p_3)\operatorname{tr}T(p_2,p_4)}{D-2}
    =\frac{s^2+u^2-t^2}{2}=-su .
$$
The propagator denominator is $-t$, giving $\kappa_{11}^2 su/t$, and interchange gives $\kappa_{11}^2 st/u$. The sign uses the mostly plus inverse $-i/(p^2-i0)$ with a factor $i$ from each interaction. The sum including the quartic contact is
$$
\kappa_{11}^2\left(\frac{su}{t}+\frac{st}{u}+2s\right)
 =\kappa_{11}^2\frac{s(t+u)^2}{tu},
$$
which proves (2). The contact term is needed even away from forward scattering.

## 3. The spin matrix fixed by one Einstein element

In the [orthogonal change of center fermions](BFSS-Particle-Space.md#2-proof-of-the-factorization), let
$\theta_0=(\theta_1+\theta_2)/\sqrt2$ and $\theta_r=(\theta_1-\theta_2)/\sqrt2$, with the graded tensor convention. In (1) the total kinematic charge is $2\theta_0(v)$, and the total dynamical charge is $k\theta_r(\gamma(n)v)$. The outgoing formulas use $n'$. These follow by adding the single particle charges. The 32 real Clifford generators act irreducibly on the ordered spin tensor product: the complex Clifford algebra is the full matrix algebra of that dimension. The identity on the center and the spin lift $L(n')L(n)^*$ on the relative module implement the required map. Thus every intertwiner is scalar times this one.

We verify that its matrix element on the chosen $h,h$ is one. Rotations in the spectator plane act on the sixteen real labels with complex structure $J=\gamma(e_a)\gamma(e_b)$ and half-angle parameter. In the Clifford polarization defined by $J$, the eight complex modes give weights from $-2$ to $2$ in steps of $1/2$. Indeed the implementer of the simultaneous rotations on the eight real planes has generator equal up to sign to $(\mathsf N-4)/2$ in units of the spatial angle, with $\mathsf N$ the occupation number. The two extreme spaces are one-dimensional, the vacuum and the top exterior power. The unit spin-two vectors $h,\bar h$ have exactly these two weights. For the two-copy module the tensor $h,h$ is the extreme-weight vector, so remains the corresponding pair of extreme vectors in the center and relative factorization, up to phase.

The orthogonal map $\gamma(n')\gamma(n)$ on the relative labels is $\exp(\theta K)$, $\theta=\arccos x$, where $K$ is the Clifford product of the two orthogonal directions in the scattering plane, with sign chosen for this rotation. It commutes with $J$ and has **complex trace zero** in this complex structure: both $\operatorname{Tr}_{\mathbb R}K$ and $\operatorname{Tr}_{\mathbb R}(JK)$ vanish by the Clifford trace of products of two and four distinct directions. Thus the path is in $SU(8)$. On the exterior algebra its continuous spin lift from identity fixes both vacuum and top degree. For example the infinitesimal action on the vacuum is minus half the complex trace and that on the top degree is half the trace. The lift is $L(n')L(n)^*$ by continuity along the arc from $n$. This proves the asserted matrix element and fixes (3), including its scalar sign. The limiting spin factors at antipodal momenta obey the exchange rule $L(-n)=\Pi L(n)$.

## 4. From the ordered amplitude to a collision operator

Here are the normalization factors, kept separate to make the longitudinal prescription explicit. Use one-particle covariant norm kernel
$$
2p^+(2\pi)^{10}\delta(p^+-p'{}^+)\delta^9(p_\perp-p'_\perp).
$$
For a longitudinal momentum unit one replace $2\pi\delta(p^+-p'{}^+)$ by $2\pi\delta_{n,n'}$, also in total momentum conservation. With each $p_i^+=1$, divide the four external legs by the square roots of $2(2\pi)^{10}$ to get ordinary Lebesgue and counting norms. At fixed conserved longitudinal momentum the ordered connected kernel becomes
$$
\frac{i}{4(2\pi)^9}\,
          \delta^9(P'-P)\delta(P'{}^- -P^-)\,\mathcal M .
$$
In the two-equal-particle Hilbert space with the full ordered measure the kernel acts with an additional factor $1/2$. Indeed the normalized creation-operator integral of an exchange-symmetric two-particle wave has prefactor $1/\sqrt{2!}$ on each side. The ordered amplitude includes both exchange terms. The identical convention makes the two free contractions give the identity on that space.

Take $P=p_1^\perp+p_2^\perp$, $p=(p_1^\perp-p_2^\perp)/\sqrt2$. The Jacobian is $d^9p_1^\perp d^9p_2^\perp=2^{-9/2}d^9P\,d^9p$. Changing both normalized waves gives the same factor $2^{-9/2}$ in the kernel. Now $P^-=|P|^2/4+k^2/2$, so after fixing $P=0$ the energy delta gives $k^7$ in ordinary area measure by $d^9p=k^7 d(k^2/2)\,d\Omega$. Finally $s^3/(tu)=8k^2/(1-x^2)$. Combining all four factors gives (4).

In the trace convention the relative potential is $-\tfrac14\sum_{ij}\operatorname{Tr}[X_i,X_j]^2$, equivalently [the wedge-square potential](BFSS-Open-Channels.md#1-inputs-and-exact-criterion). If using a matrix convention with potential coefficient $-1/(4(2\pi l_p^3)^2)$ at unit longitudinal radius, the coupling-one normalization gives $2\pi l_p^3=1$. Independently, equating (4) with [the matrix amplitude (1)](BFSS-Threshold-Amplitude.md#theorem-1-the-threshold-collision-operator) gives
$$
\kappa_{11}^2=\frac{2^{9/2}(2\pi)^9}{256\pi^4(\sqrt2)^3}
                         =16\pi^5 .
$$
These agree in the gravitational convention stated after (4). $\square$

[Checks](checks/check_bfss_einstein_tree.py) cover the reduced metric, the two exchanges and contact, spin invariance, phase-space conversion and coupling. This comparison uses equal longitudinal momenta at finite matrix size two. It does not establish a continuum limit in longitudinal momentum, tree equivalence at nonzero longitudinal transfer, or a covariant spacetime theory at finite matrix size.
