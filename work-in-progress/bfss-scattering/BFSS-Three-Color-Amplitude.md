# The first composite matrix amplitude and the Einstein crossed channel

At total longitudinal momentum three there is a massless two-particle channel with unequal momenta $1+2$. An incident constituent can leave in the outgoing composite. We determine the leading low-energy scattering operator of this channel, including the crossed denominator due to nonzero longitudinal transfer. Its coefficient follows from the **normalized two-body bound state** and the charge identities. It can be compared with the tree calculation at eleven-dimensional momenta directly.

## 1. Result

Use the relative physical SU(3) BFSS system with coupling one. Write $S_{12}(k)$ for the $1+2$ to $1+2$ compression at relative energy $k^2/2$ with the internal ground states. The relative coordinate is $c=\sqrt{2/3}(x_1-x_{23})$. Its momentum is $k n$, $n\in S^8$. In the angular space $\mathcal A=L^2(S^8,d\Omega;\mathcal S)$ the measure is ordinary area and **all** harmonic degrees occur. We use the exact spin lift $L(n)$ of [the charge representation](BFSS-Supersymmetric-Scattering.md#5-untwisting-the-clifford-action-and-exchange). It acts on the relative slow module; the free total trace spin is suppressed.

### Theorem 1. The whole massless two-particle block at size three

With $x=n'\cdot n$,
$$
\boxed{\displaystyle
 S_{12}(k)=1+i k^9 \mathcal K+o_{\rm op}(k^9),\qquad
 \mathcal K(n',n)=
 \frac{\sqrt6}{64\pi^4}
       \frac{L(n')L(n)^*}{(1-x)(5+4x)} .}
\tag{1}
$$
The statement uses the continuous representative near zero. The omitted-channel probability is $o(k^9)$ uniformly on unit angular inputs. The operator $\mathcal K$ is strictly positive as a quadratic form. Its scalar multipliers after the spin change are
$$
\lambda_\ell=\frac{4\sqrt6}{9}\frac{\ell!}{(\ell+6)!}
             \big(1+(-1)^\ell r_\ell\big),\qquad
0<r_\ell\le(8/9)^{\ell+1},\qquad \ell=0,1,2,\ldots
\tag{2}
$$
with the integral for $r_\ell$ given in Section 5. Each fixed orbital degree has a nonzero leading phase. The norm error in (1) is absolute, including on the sum of arbitrarily high harmonics.

At $\kappa_{11}^2=16\pi^5$ the term $i k^9\mathcal K$ agrees with the [Einstein tree and its 32-charge continuation](BFSS-Einstein-Tree.md#theorem-1-matching-with-absolute-normalization) evaluated in the momentum assignment of Section 6. The crossed line now carries **one unit of longitudinal momentum**. The calculation uses the complete finite-size collision operator, with the three-free-particle channel allowed throughout. It does not presume elastic unitarity of $S_{12}$.

## 2. Two traces and a bounded recovery operation

By [the exact angular reduction of the massless pair blocks](BFSS-Particle-Space.md#5-matrix-valued-two-particle-partial-waves) and [the continuous stationary representative](BFSS-Three-Color-Source.md#proposition-1-elastic-block), the kernel of $S_{12}(k)-1$ is
$$
L(n')L(n)^* s_k(x)
$$
for a scalar zonal kernel $s_k$ which need not be even. Denote the normalized spin trace by $T_{0,k}$ and the trace after multiplication by $\Pi$ by $T_{\Pi,k}$, with $\operatorname{tr}1=1$. We have the exact identities
$$
\begin{split}
T_{0,k}&=\frac{(1+x)^4}{16}s_k,\qquad
T_{\Pi,k}=\frac{(1-x)^4}{16}s_k,\\
\mathcal D(T_{0,k},T_{\Pi,k})&:=(1-x)^4 T_{0,k}-(1+x)^4 T_{\Pi,k}=0,\\
s_k&=\frac{16(T_{0,k}+T_{\Pi,k})}{(1+x)^4+(1-x)^4}.
\end{split}
\tag{3}
$$
Indeed the ordinary trace is the eighth power of the spin half-angle cosine, and insertion of $\Pi$ replaces $n$ by $-n$ in the spin factor. As in [the trace reconstruction proof](BFSS-Threshold-Amplitude.md#2-a-trace-relation-on-the-full-sphere), the operations on operators in (3) are bounded in norm: smooth kernel multipliers extend locally to Euclidean Fourier integrals with integrable transform. All kernel identities apply to distributions.

Denote the pair of traces by $\mathbf T_k$. Suppose one knows the leading asymptotic of its compression to ordinary degrees at least $l$, with $1\le l\le4$, after a scalar rescaling. For a zonal pair the missing part consists of a pair of polynomials in $x$ of degree at most $l-1$. On that finite-dimensional space $\mathcal D$ is injective because the relatively prime fourth powers in (3) would have to divide those polynomials. Thus its inverse on its image is bounded. In particular if the high compression of the rescaled pair agrees up to $o_{\rm op}(1)$ with that of a fixed zonal pair $\mathbf T$, the full rescaled pair converges in norm to $\mathbf T$ plus a unique pair of polynomials of degree at most $l-1$ satisfying (3) after addition. Indeed the images under $\mathcal D$ of the missing differences tend to $-\mathcal D\mathbf T$ and their range is closed. This proof uses no a priori asymptotic of the omitted harmonics.

## 3. How much freedom the local terms have

In the [source expansion (9)–(11)](BFSS-Three-Color-Source.md#5-the-free-resolvent-in-the-pairing), take the two traces of $-2\pi i\{d,F^{(m)}\}$ and average by spatial rotations. Denote the resulting pair by $\mathbf T_m^{\rm loc}$, where the superscript indicates a position-space differential coefficient. This averaging is allowed even though the lift used a chosen spinor: the **exact** traces are invariant and compression by ordinary angular degree commutes with rotations. Averaging bounded operators weakly is norm contractive. The exchange term is already covariant in its [charge-independent form](BFSS-Constituent-Exchange.md#theorem-1-exchange-residue-and-absence-of-a-self-term).

We claim that on the indicated harmonic compressions the local pairs can be represented by full-sphere ordinary kernels of the following types. $P_j$ denotes any polynomial of degree at most $j$ and stands for possibly different polynomials for the two components.
$$
\begin{array}{c|c|c}
 m&\text{term in scattering}&\text{local kernel type}\\ \hline
6&k^5&P_2(x)/(1-x)^3\\
7&k^6&P_2(x)/(1-x)^{5/2}\\
8&k^7&P_2(x)/(1-x)^2\\
9&k^8&P_2(x)/(1-x)^{3/2}\\
10&k^9&P_2(x)/(1-x)+P_1(x)\log(1-x).
\end{array}
\tag{4}
$$

For proof use the biform [of the three-color lift, (14)](BFSS-Three-Color-Lift.md#proposition-2-residual-and-local-pairing-estimates). Its coefficients at total derivative order $j$ are homogeneous of degree $j-m$ in center position, and $j\le4$. This bound uses the elimination of the third derivative in [the square calculation](BFSS-Three-Color-Lift.md#5-removing-the-slow-charge-defects-and-the-third-derivative). Extend coefficients by the finite-part prescription of [the two-body Fourier argument](BFSS-Threshold-Amplitude.md#3-the-singular-part-of-the-exterior-coefficient). For $m\ge9$ any contact ambiguities have total differential order at most $m-9\le1$ before the external $d$ factors. They vanish on the compressions used for that calculation since the two waves, including the side with $d$, have combined vanishing order at least three. For $m<9$ the coefficients are locally integrable.

Put $q=n'-n,\ a=(n'+n)/2$. The Fourier kernel, before restriction to the unit sphere and with $d$ replaced by its linear symbol on the appropriate momentum, is polynomial in $a$ of degree at most **five**. It has joint degree $m-8$ in $q,a$, allowing a logarithm of $|q|$ times a homogeneous polynomial of that total degree. This follows by Fourier transformation in nine variables, multiplication by the two derivative monomials and one further momentum from the anticommutator. The original Fourier coefficients have degrees $m-j-9$. For $m=6$ the order on the left lift is zero and the right has order at most three, so the worst Fourier degree is $-6$; for $m\ge7$ it is again at least $-6$. These singularities are integrable on the eight-sphere with a uniform integral bound. A large-radius position cutoff gives convergence to the stated kernels by convolution and domination by $C(1+|q|^{-6})$ on compact transfer sets, just as in the two-body proof. Position integrability on the compressed tests follows from [the shell bounds (12)](BFSS-Three-Color-Source.md#6-separating-the-direct-terms). Thus there is no measure concentrated on the angular diagonal missing from this computation.

After taking either trace and averaging, on $a\perp q$ the polynomial in $a$ is invariant under the rotations fixing $q$ and uses only $|a|^{2j'}$, $j'=0,1,2$. Its terms away from zero transfer are therefore proportional to
$$
(1+x)^{j'} (1-x)^{(m-8)/2-j'} .
$$
An anomalous logarithm at $m=9$ has a rotation-invariant linear polynomial multiplying it, necessarily zero. At ten it can have only a degree-two invariant polynomial, giving at most a linear polynomial in $x$. This proves (4).

## 4. Canceling the lower powers and fixing the answer

We apply the bounded recovery in Section 2 repeatedly. All statements here are about norm limits on the entire sphere.

* At order $k^5$ the [direct expansion](BFSS-Three-Color-Source.md#6-separating-the-direct-terms) holds on **all** inputs, and the propagation term is $O(k^7)$ by [(3) and (9) of the source proof](BFSS-Three-Color-Source.md#5-the-free-resolvent-in-the-pairing). Thus $\mathbf T_k/k^5$ tends to the first pair in (4). The common denominator cancels out of the relation $\mathcal D=0$. Each numerator has degree at most two, so both are zero.
* At orders $k^6,k^7,k^8$ use the compression to degrees at least two. Its propagation term is $O(k^9(1+|\log k|))$. For each successive order the earlier local pairs vanish on this compression, as verified below. The limit after recovery can contain a missing polynomial pair of degree at most one. For the half-integer denominator at seven and nine in the weight column of (4), the identity $\mathcal D=0$ forces the part with this denominator to vanish separately. Indeed a nonzero polynomial times a strictly half-integral power of $1-x$ cannot equal a polynomial on $-1<x<1$, by its order at one. The two numerators of degree at most two must therefore vanish by the fourth powers; so must the missing polynomials. At weight eight the common denominator $(1-x)^2$ gives numerators of degree at most three, even after adding the missing polynomials. The same fourth powers force zero. If a local term in this step is canceled by a missing polynomial it vanishes on the entire compression to degrees at least two, as needed in the next step.
* At $k^9$ use degrees at least three. By (9)–(11) of the source proof and [the exchange theorem](BFSS-Constituent-Exchange.md#theorem-1-exchange-residue-and-absence-of-a-self-term), the two leading traces on this compression are the last pair in (4) plus the exchange traces. Recovering the full sphere adds at most two polynomials of degree at most two, one in each trace. The logarithmic coefficients must vanish by (3), since a nonzero polynomial times $\log(1-x)$ cannot extend meromorphically across one, and the logarithmic polynomials have degree less than four. Thus both traces have the form
  $$
  T_\alpha(x)=\frac{N_\alpha(x)}{(1-x)(5+4x)},\qquad
           \deg N_\alpha\le4,\qquad \alpha=0,\Pi .
  $$
  The exact relation in (3) now forces
  $$
  N_0=C(1+x)^4,\qquad N_\Pi=C(1-x)^4 .
  $$
  The coefficient of $1/(5+4x)$ in the ordinary trace is the one computed in [the spin contraction](BFSS-Constituent-Exchange.md#4-kinematics-and-the-spin-contraction). The local and missing terms are regular at $x_*=-5/4$. Therefore
  $$
  16C=\frac{1-x_*}{((1+x_*)/2)^4}
             \frac{i\sqrt6}{589824\pi^4}
      =\frac{i\sqrt6}{64\pi^4}.
  $$
  The independently calculated parity ratio $3^8$ agrees with $((1-x_*)/(1+x_*))^4$.

Applying the bounded last operation in (3) and restoring the spin factors proves (1). In particular the direct forward strength has been fixed from a constituent-exchange coefficient, with no choice of low partial-wave subtraction.

## 5. Partial waves and the other channels

After untwisting the charges use
$$
\frac{1}{(1-x)(5+4x)}=\frac19\left(\frac1{1-x}+\frac1{5/4+x}\right).
$$
The [Jacobi integration of the forward kernel](BFSS-Threshold-Amplitude.md#5-the-partial-waves) gives eigenvalue $256\pi^4 \ell!/(\ell+6)!$ on degree $\ell$. Reflection gives $(-1)^\ell$ in the second kernel, and the same Rodrigues integration by parts gives the ratio
$$
 r_\ell=
 \frac{\displaystyle\int_{-1}^1
       (1-x^2)^{\ell+3}(5/4-x)^{-\ell-1}\,dx}
      {\displaystyle\int_{-1}^1
       (1-x^2)^{\ell+3}(1-x)^{-\ell-1}\,dx} .
$$
The ratio $(1-x)/(5/4-x)$ is at most $8/9$, proving (2) and strict positivity. The leading coefficient is self-adjoint before multiplication by $i$. By [finite-size completeness](BFSS-Completeness.md#theorem-1-all-scattering-channels), the omitted-channel probability operator is $1-S_{12}^* S_{12}$ at almost every energy. Equation (1) gives $o_{\rm op}(k^9)$ for this positive operator, with the continuous representative on the elastic side.

## 6. Comparison with an Einstein process carrying longitudinal momentum

Take zero total transverse momentum, incoming and outgoing plus momenta $(1,2)$, with transverse momenta $\pm\sqrt{\mu}\,k n$ and $\pm\sqrt{\mu}\,k n'$ respectively, $\mu=2/3$. With mostly plus metric,
$$
s=3k^2,\qquad t=-\tfrac43 k^2(1-x),\qquad u=-\tfrac13 k^2(5+4x).
$$
The crossed transfer connects legs with plus momenta one and two. The [circular Einstein calculation](BFSS-Einstein-Tree.md#2-a-circularly-polarized-einstein-tree) uses just the three invariants and spectator polarization directions. Its result is $\kappa_{11}^2 s^3/(tu)$ also here. The orthogonal combination of the two fermion colors has center weights $(1,\sqrt2)/\sqrt3$ and relative weights $(\sqrt2,-1)/\sqrt3$. Thus the summed kinematic charge is $\sqrt6$ times the center generator and the dynamical one is $k\theta_r(\gamma(n)v)$, as in [the general particle representation](BFSS-Particle-Space.md#3-the-32-charges). The [extreme-weight proof](BFSS-Einstein-Tree.md#3-the-spin-matrix-fixed-by-one-einstein-element) gives exactly the same relative spin matrix in the unique 32-charge continuation.

With the [same longitudinal prescription](BFSS-Einstein-Tree.md#4-from-the-ordered-amplitude-to-a-collision-operator), the four leg normalizations give $1/(8(2\pi)^9)$. There is no factor $1/2$ on a single ordered representative with distinct momentum labels: the normalized restriction to this representative multiplies a symmetric wave by $\sqrt2$ on both sides, canceling that factor. The Jacobian for total and relative momenta is $\mu^{9/2}$, by $p_1=P/3+\sqrt\mu\,p$, $p_2=2P/3-\sqrt\mu\,p$. With the energy density $k^7$ the scalar connected tree kernel is therefore
$$
\frac{i\,\mu^{9/2} k^7}{8(2\pi)^9}
          \,\kappa_{11}^2\frac{s^3}{tu}
 =\frac{i\sqrt6\,k^9}{64\pi^4(1-x)(5+4x)}
                   \quad\text{at }\kappa_{11}^2=16\pi^5 .
$$
This is (1) with the coupling already fixed at size two. $\square$

[Checks](checks/check_bfss_three_amplitude.py) test the rational reconstruction, absence of low-order freedoms, the tree normalization and partial-wave ratios. The calculation treats a nonzero crossed transfer within one unordered two-particle list. Different incoming and outgoing lists first occur at higher total plus momentum. A large-size Lorentz limit is a separate question.
