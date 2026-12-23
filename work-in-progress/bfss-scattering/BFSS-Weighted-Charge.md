# The weighted BFSS supercharge at every finite size

We classify the power weights at which a zero-energy equation changes its boundary data. The answer uses **all partitions**, including configurations with several simultaneous large separations. The multiplicities are given by a finite permutation sum. The actual square-integrable bound state removes one linear asymptote. Its missing combination involves all the binary channels, with the coefficients measured by four-point scattering.

## 1. Spaces and statements

Use the undeformed relative physical system at fixed size $N\ge2$, one unit spinor $v$ and its self-adjoint supercharge $Q=Q_v$, $Q^2=H_N$. Let $r=|X|$, $w=(1+r^2)^{1/2}$ and
$$
 L_a=\{u:w^a u\in L^2\},\qquad
 \mathcal D_a=\{u\in L_a: Q u\in L_{a+1}\},\qquad
 Q_a:\mathcal D_a\longrightarrow L_{a+1}.
$$
The domain has the graph norm and $Q u$ is distributional. All spaces are physical, including the Gauss constraint. We count complex dimensions. A generalized zero solution in this note solves **one first-order equation** $Q_v u=0$. It need not be annihilated by all sixteen charges. It automatically solves the Hamiltonian equation.

For each unordered proper partition $\pi$ into $k$ blocks use the [physical center space](BFSS-Cluster-Thresholds.md#1-operator-and-channels) of dimension $d_\pi=9(k-1)$, with spin module $\mathcal S_\pi$ and permutation group $G_\pi$ of equal blocks. Use the ordinary full labeled norm on invariant data, with the corresponding unitary lifts. Write $V_\pi$ for the real color hyperplane perpendicular to the vector of square roots of masses. It has dimension $k-1$, and $Z_\pi=V_\pi\otimes\mathbb R^9$. Denote the induced action of $\sigma\in G_\pi$ on $V_\pi$ by $g_\sigma$. Set
$$
 \sum_{\ell\ge0} m_{\pi,\ell}t^\ell
  =\frac{1-t}{|G_\pi|}\sum_{\sigma\in G_\pi}
      \frac{\det(1+g_\sigma)^8}{\det(1-tg_\sigma)^9}.
\tag{1}
$$
Use the following multiset, adding the multiplicities when entries agree and omitting zero multiplicities:
$$
 \mathcal R_N:\quad
 -\frac{d_\pi}{2}-\ell,\qquad \frac{d_\pi}{2}-1+\ell,
 \qquad\text{each with multiplicity }m_{\pi,\ell}.
\tag{2}
$$
Write $m(\delta)$ for the combined multiplicity. The two entries in each pair add to $-1$.

### Theorem 1. Exact exterior bound, Fredholm criterion and index

At every real $a$,
$$
 \boxed{\displaystyle
 \lim_{R\to\infty}\inf_{\mathrm{supp}\,u\subset\{r>R\}}
  \frac{\|r^{a+1} Q u\|^2}{\|r^a u\|^2}
       =\tfrac12\operatorname{dist}(a,\mathcal R_N)^2 .}
\tag{3}
$$
Use nonzero smooth compact physical tests. The map $Q_a$ is Fredholm precisely for $a\notin\mathcal R_N$. There its index is
$$
\boxed{\displaystyle
 \operatorname{ind} Q_a=
 \begin{cases}
  \#\{\delta\in\mathcal R_N:a<\delta<-1/2\},&a<-1/2,\\
 -\#\{\delta\in\mathcal R_N:-1/2<\delta<a\},&a\ge-1/2 ,
 \end{cases}}
\tag{4}
$$
with multiplicities. Its cokernel in the unweighted pairing is the kernel at $-1-a$. For $a\ge-1/2$ the kernel is the single normalized state line if $a<9/2$, and zero otherwise. For negative weights use (4) and the cokernel rule. **At an exceptional weight**, the kernel equals that at a sufficiently close larger weight.

In particular the range for $-9/2<a<7/2$ consists exactly of inputs orthogonal to the normalized zero state $\Phi_N$ of [OpenAI, Theorem 1.1 and Proposition 2.5](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). For $0\le a<7/2$ the inverse chosen perpendicular to that state satisfies
$$
 \|w^a Q^{-1}f\|\le C_a\|w^{a+1} f\|,\qquad f\perp\Phi_N .
\tag{5}
$$
The first loss of this estimate is at $a=7/2$.

### Theorem 2. Generalized zero solutions and their leading data

The negative entries of (2) count the possible leading free **polynomial** solutions. A jump at $-d_\pi/2-\ell$ supplies homogeneous degree-$\ell$ polynomials on $Z_\pi$ killed by the free center charge and satisfying the exchange conditions. At a common weight take the direct sum over the partitions. The leading polynomials are lifted with the internal normalized zero states. Their coefficients determine a generalized zero solution modulo solutions of strictly smaller weighted growth. Every choice occurs except for **one linear condition at weight $-11/2$**.

Explicitly, write $D_\pi=-i C_\pi(\partial_c)/\sqrt2$ for the free center charge, with Hermitian Clifford matrices $C_\pi$. In the binary channels let $Y$ be the [unit angular singlet](BFSS-Constituent-Exchange.md#3-moving-the-free-equation-to-a-pair-diagonal). For homogeneous linear leading data $P_\pi$ restricted to the unit sphere the condition is
$$
 \boxed{\displaystyle
 \sum_{\pi=(m,N-m),\,m\le N/2}
        \overline{a_\pi}\,
     \int_{S^8} Y(n)^* C_\pi(n) P_\pi(n)\,d\Omega_8(n)=0,}
\tag{6}
$$
where, in [the scattering phase convention](BFSS-All-Size-Amplitude.md#theorem-1-all-binary-splitting-coefficients-and-all-massless-pair-amplitudes),
$$
 a_\pi=\frac{\sqrt{3780}\,N^{1/4}[m(N-m)]^{3/4}}
                   {\sqrt{1+\mathbf1_{\{2m=N\}}}} .
$$
There are $128(N-1)$ independent constant data, and $1024(N-1)-1$ independent linear data. These are the dimensions **in addition to** all lower growth solutions. The exact meaning of the asymptotic quotient, also for higher-degree data, is in Section 4.

## 2. The free angular operator

In a single center space suppress $\pi$ and set $R=|c|$, $n=c/R$. The Clifford symbol $C(\xi)$ has square $|\xi|^2$. In polar coordinates
$$
 i\sqrt2 D=C(n)\big(\partial_R+R^{-1}B\big),\qquad
 B=\sum_{i<j} C_i C_j(n_i\partial_{n_j}-n_j\partial_{n_i}).
$$
The angular operator is symmetric, preserves each finite-dimensional space of ordinary harmonics, and commutes with the joint permutations. Direct use of the Clifford relations gives
$$
 B C(n)=C(n)(d-1-B),\qquad
 \Delta_{S^{d-1}}=(d-2)B-B^2 ,
\tag{7}
$$
the latter by squaring the differential expression. Thus on degree $\ell$ the two possibilities for $B$ are $-\ell$ and $d-2+\ell$, with only the first on constants. The first gives precisely the restriction of a homogeneous degree-$\ell$ polynomial killed by $D$, often called a monogenic polynomial. Every such polynomial is harmonic. The second family as $\ell$ varies is exactly $C(n)$ times this first family by (7), now with eigenvalues $d-1+\ell$ indexed by the degree **before** multiplication. Hence these are full eigenspaces with equal multiplicities under exchange.

To count the first family, $C(\partial)$ maps homogeneous polynomial spinors of degree $\ell$ onto those of degree $\ell-1$. In the polynomial inner product with squared monomial norms the multi-index factorials, its adjoint is multiplication by $C(c)$, injective since its square is $|c|^2$. Surjectivity persists by permutation averaging. Subtract the dimensions at the two degrees. The generating function for the trace on symmetric polynomials is $\det(1-tg_\sigma)^{-9}$ by diagonalizing the orthogonal color action. The spin trace is $\det(1+g_\sigma)^8$ since there are eight complex fermion modes per relative color and the [permutation action is the exterior action](BFSS-Particle-Space.md#2-proof-of-the-factorization). This proves (1). For example an even cycle makes the numerator zero. With all cycles odd the numerator is $256^{\#\mathrm{cycles}-1}$. In a binary partition the resulting series is $256/(1-t)^8$ for an unequal pair and $128/(1-t)^8$ for an equal pair. Summed over binaries this gives $128(N-1)/(1-t)^8$.

For a free test set $s=\log R$ and $u(c)=R^{-d/2-a}v(s,n)$. Then
$$
 \|R^a u\|^2=\int |v|^2\,ds\,d\Omega,\qquad
 2\|R^{a+1}D u\|^2=\int |(\partial_s+B-d/2-a)v|^2\,ds\,d\Omega .
\tag{8}
$$
On compact supports the cross term vanishes. For each eigenvalue of $B$ the shift $B-d/2$ is exactly an entry of (2). On a Dirichlet log interval of length $A_0$ the first quotient is therefore half the sum of $\pi_{\rm circ}^2/A_0^2$ and the squared distance to the nearest allowed entry for this partition.

## 3. From annuli to a Fredholm estimate

On the physical annulus $L<r<e^{A_0}L$ the first quotient in (3) tends to the minimum of the just-computed free values. Here are the details for a weighted **charge output**, since the usual energy estimate concerns an unweighted output. Scale positions by $L$ as in [the annulus extraction](BFSS-Infrared-Spectrum.md#2-passing-the-whole-annulus-problem-to-the-center-spaces). The scaled operator is $LQ$ and the powers of $L$ cancel. The scaled weights are bounded and bounded away from zero on this fixed annulus. Apply [OpenAI, Propositions 5.2, 6.3, 6.5 and Lemma 6.4](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf) at mass zero, $h=L^3$, using the chosen charge. Equivalently rotate a fixed unit spinor by the transitive spin action. The limiting profiles exhaust the weighted input norm and have the Dirichlet supports in all proper center spaces. In the duality proof of Proposition 6.5 use the free tests multiplied by $|c|^{a+1}$. Their lifts agree in norm up to $o(1)$ with the original lifts multiplied by the scaled radial weight, since the fast and internal profiles concentrate at the centers and the graph corrections are small in norm. We can use a bounded smooth continuation of the weight off the annulus. This gives the sum of the squared weighted center charge norms as a lower bound. Conversely corrected test lifts recover both weighted norms by the same concentration, also on the charge outputs. Smooth center tests away from coincidences are a core in the annulus by codimension nine. This proves the first quotient assertion, including the upper bound. Compact graph approximation and support margins allow smooth physical tests.

Localize in squares with fixed smooth bumps on the log-radius line of support length $A_0$, scaled so the summed squared log derivatives are $O(A_0^{-2})$. In the squared weighted charge norm the cross terms vanish and the extra cost is at most $C A_0^{-2}\|r^a u\|^2$ by the Clifford product rule. Let the inner radius go to infinity and then $A_0\to\infty$. The opposite bound uses just one annulus. This proves (3).

For a nonexceptional weight (3), a fixed inner cutoff and local ellipticity give
$$
 \|u\|_{\mathcal D_a}\le C_a
   \big(\|Q u\|_{L_{a+1}}+\|\mathbf1_{\{r\le R_0\}}u\|\big).
\tag{9}
$$
Compact smooth physical tests are dense in this graph norm. The radial truncation error is bounded by the $L_a$ norm in an escaping shell, and compact approximation uses local ellipticity followed by averaging over the compact gauge group. Local ellipticity on physical solutions follows also by averaging the ambient distributional tests. The last map in (9) is compact on graph-bounded sets by local $H^1$ regularity. Thus the kernel is finite dimensional, and on its graph-orthogonal complement the compact term can be dropped by contradiction on a normalized sequence. This proves closed range. The annihilator of the range under the ordinary pairing consists exactly of the $L_{-1-a}$ solutions of $Q u=0$, by density and the distributional equation. The reflected weight is nonexceptional too, proving Fredholmness. At a root, annuli escaping to infinity give graph-bounded unit $L_a$ tests with charge norm tending to zero. They tend weakly to zero in the graph space, contradicting any Fredholm bound. The index is constant on each complementary interval: identify all domains with $\mathcal D_0$ by multiplication by $w^a$ and the targets with $L_1$ by the same multiplication. The conjugated operator varies continuously by the product rule.

## 4. Crossing one exceptional weight

Fix $\delta$ in (2), let $a=\delta-\epsilon$, $b=\delta+\epsilon$, $0<\epsilon<1/20$. The other distinct roots are at least $1/2$ from $\delta$. Write $\mathcal M_\delta$ for the direct sum of the angular eigenspaces $B=d_\pi/2+\delta$ on the proper partitions. For $Y_0\in\mathcal M_\delta$ set
$$
 (\mathcal P_\delta Y_0)_\pi(c)=
   R^{-d_\pi/2-\delta}Y_{0,\pi}(\widehat c).
$$
It solves the free charge equation off zero. Use the [third-order lifts $I_\pi$](BFSS-Unequal-Separations.md#theorem-1-third-order-decay-in-the-minimum-separation) for this spinor, cut off at a fixed small center radius before application. Write $\mathcal E_\delta Y_0$ for the sum of these lifts on the homogeneous functions. The full-measure version of the scalar-center lifts with internal particles is denoted by $J_\pi$.

### Lemma 3. The asymptotic quotient

If $u\in L_a$ and $Q u=f\in L_{b+1}$, there is a unique $Y_0\in\mathcal M_\delta$ with
$$
 \boxed{\displaystyle
    u=\mathcal E_\delta Y_0+u_b,\qquad u_b\in\mathcal D_b .}
\tag{10}
$$
Conversely every prescribed $Y_0$ gives an element of this quotient by $\mathcal E_\delta$. In the assertion just about $L_b$ remainders one may use $J_\pi$ in place of $I_\pi$.

**Proof, estimates on center tests.** Write
$\mathsf U_L\varphi(c)=L^{-d_\pi/2}\varphi(c/L)$.
For smooth data in a fixed center annulus, allowed to meet all pair coincidences,
$$
 \|(Q I_\pi-I_\pi D_\pi)\mathsf U_L\varphi\|\le C_\varphi L^{-3},
 \qquad \|(I_\pi-J_\pi)\mathsf U_L\varphi\|\le C_\varphi L^{-1}.
\tag{11}
$$
This is [the unequal-separation estimate (1)](BFSS-Unequal-Separations.md#theorem-1-third-order-decay-in-the-minimum-separation). Each inverse power of the minimum separation of exponent at most three is square integrable in the unit annulus because each pair has nine relative dimensions. Derivatives of the scaled input cost $L^{-1}$ each. Constants use only finitely many smooth seminorms, and the outputs are supported in a fixed enlargement of this physical annulus at scale $L$ by the differential construction and tube cutoff. The same estimates hold locally for homogeneous data by inserting smooth shell cutoffs equal to one on a larger center interval. In particular the lift of a mode has shell norm $O(L^{-\delta})$, its difference from the scalar lift costs $O(L^{-\delta-1})$, and its charge costs $O(L^{-\delta-3})$ there, since the free homogeneous charge is zero. This gives $\mathcal E_\delta Y_0\in L_a$, $Q\mathcal E_\delta Y_0\in L_{b+1}$.

On smooth tests we also have
$$
 \langle J_\pi\mathsf U_L\varphi,J_\sigma\mathsf U_L\psi\rangle
  =\mathbf1_{\pi=\sigma}\langle\varphi,\psi\rangle+O_{\varphi,\psi}(L^{-1/4}).
\tag{12}
$$
Indeed truncate the center momenta to $L^{-1/2}$, at an arbitrarily high inverse-power cost with enough smooth derivatives. Use [the almost orthogonality bound (14)](BFSS-Infrared-Resolution.md#5-almost-orthogonality-of-the-comparison-spaces). In particular, tests belonging to different numbers of centers are separated in (12). Neither (11) nor (12) assumes a uniform lower bound on the scaled separations.

**Proof, the limiting coefficients.** Put $u_\pi=J_\pi^*u$, defined on compact center annuli by localization. For a fixed critical unit angular vector $Y_*$ in this partition let
$$
 B_*(s)=e^{(d_\pi/2+\delta)s}
    \int_{S^{d_\pi-1}} Y_*(n)^* u_\pi(e^s n)\,d\Omega(n).
$$
This is locally square integrable at large $s$. On any fixed bounded log interval translated by $\log L$, the distributional derivative satisfies, for a sufficiently large fixed integer $M$,
$$
 \|B_*'\|_{H^{-M}}\le
 C\big(L^{\delta-a-1}\,U_L+L^{\delta-b}\,F_L\big),
\quad U_L=\|u\|_{L_a(r\asymp L)},\quad
 F_L=\|f\|_{L_{b+1}(r\asymp L)} .
\tag{13}
$$
Here and below the enlarged shells are fixed multiples of $L$. To verify the estimate, for a smooth test $\varphi$ pair $\mathsf U_L^* u_\pi$ with $D_\pi\varphi$. Pass to physical coordinates using $J_\pi\mathsf U_L D_\pi\varphi=L J_\pi D_\pi\mathsf U_L\varphi$. Replacing $J_\pi$ by $I_\pi$ costs $C_\varphi L^{-a-1}U_L$, and replacing $I_\pi D_\pi$ by $Q I_\pi$ costs $C_\varphi L^{-a-2}U_L$ by (11). Moving $Q$ across gives the bound $C_\varphi L^{-b} F_L$. In scaled coordinates use the angular test $C_\pi(n)Y_*$ times an arbitrary smooth radial function supported inside the interval. Equation (8), or the polar first-order expression before it, converts this pairing after multiplication by $L^\delta$ into the derivative in (13), with fixed smooth nonvanishing radial factors absorbed in the test. Finite smooth seminorms of the radial test are bounded by a sufficiently high Sobolev norm. This proves (13).

Take $L$ in a geometric progression with log spacing one. Both $U_L$ and $F_L$ are square summable there. Subtract the average against a fixed smooth bump of integral one in each translated interval. A test of integral zero has a compactly supported primitive on a common enlargement, with controlled Sobolev norm. Consequently (13) bounds both the difference from the local average in smooth tests and the change of that average on the next interval. Since $b-a<1$, the right side is $L^{\delta-b}$ times a square-summable sequence. The averages therefore tend to a common limit $c_*$. Summing their differences from each interval to infinity keeps this same bound, by convolution of a square-summable sequence with a geometric sequence of ratio $e^{\delta-b}<1$. The conclusion on any fixed finite enlargement, uniformly on bounded smooth test families, is
$$
 |\langle u,J_\pi\mathsf U_L(\psi(R)Y_*)\rangle
   -\langle \mathcal P_\delta Y_0,\mathsf U_L(\psi(R)Y_*)\rangle|
        \le C L^{-b} e_L,\qquad (e_L)\in\ell^2,
\tag{14}
$$
where $Y_0$ has components $c_*$ in an orthonormal list of the critical angular vectors. In the free pairing use the appropriate partition. By (11) and (12) the second term can equivalently be replaced by the physical pairing with $\mathcal E_\delta Y_0$, since $b-\delta<1/4$. In particular this lift has precisely the prescribed coefficients, and $L_b$ inputs have zero coefficients.

**Proof, promotion to the physical norm.** Subtract $\mathcal E_\delta Y_0$ and call the remainder $v$. Thus $v\in L_a$, $Qv\in L_{b+1}$, and the critical overlaps in (14) for $v$ are bounded by $C L^{-b}e_L$. We give the estimate that forces $v\in L_b$. For fixed log length $A_0$ there are finitely many critical tests $\varphi_i=\psi_i(R)Y_i(n)$ over the partitions in $\mathcal M_\delta$ such that on each sufficiently distant annulus $L<r<e^{A_0}L$,
$$
 \|r^{b+1}Q V\|^2+
   C L^{2b}\sum_i|\langle V,J_{\pi_i}\mathsf U_L\varphi_i\rangle|^2
       \ge \tfrac1{16}\|r^b V\|^2 .
\tag{15}
$$
Otherwise use increasing finite families from a countable dense set of critical radial tests, and penalty constants and inner radii tending to infinity. Normalize by $\|r^b V\|=1$ and apply the scaled annulus argument of Section 3 to $L^b V$ in unitary scaled coordinates. Every limiting critical component vanishes by the test identities. Here the scalar-center $J_\pi$ give the same limiting tests as the profile lifts, as in [the test comparison for binary tails](BFSS-Binary-Tails.md#3-an-annulus-estimate-after-testing-the-binary-components). For more centers first discard a fixed small neighborhood of the coincidences in the scaled tests at uniformly small cost by boundedness of $J_\pi$, then use that comparison on compact separated supports, where the internal states can be truncated to bounded size. Formula (8) on all remaining components gives a lower bound $\tfrac12(1/2-\epsilon)^2>1/16$, contradicting the unit norm and the violation.

Apply (15) with a smooth partition in squares of the log line as in Section 3 to the exterior part of $v_M=(1+r/M)^{a-b}v$, using a fixed inner cutoff. For fixed $M$ this belongs to $\mathcal D_b$, by the product rule. The penalty sum is bounded independently of $M$. In fact in each test move the physical shell bump and the multiplier to the right, replacing $r$ there by the center radius $R$. Their scaled radial derivatives are bounded uniformly, so the resulting terms are controlled by (14). The replacement error is $O(L^{-a-1}U'_L)$ for a square-summable sequence $U'_L$ of local norms of $v$ in $L_a$. This follows from $|r-R|\le |Y_{\rm int}|+|z_{\rm fast}|$ on the tube, the bounded first moments of the zero states and the uniformly bounded normal first moments on the support of $J_\pi$. After multiplication by $L^b$ these errors are square summable. We may use bumps of any fixed large width $A_0$ on integer translates, normalized to a partition in squares, with squared derivative sum at most $C/A_0^2$.

The localization loss in (15) is then absorbed by taking $A_0$ large. The derivative of the remaining weight costs at most $(b-a)\|r^b v_M\|/\sqrt2$ in the output norm, except for the fixed inner transition. Since $(b-a)/\sqrt2<1/10$, the resulting inequality bounds $\|r^b v_M\|$ uniformly by a constant depending on $v$ and $Qv$. Letting $M\to\infty$ proves $v\in L_b$. The charge belongs to $L_{b+1}$ already. This proves (10) with uniqueness from (14). $\square$

## 5. The index jump and the generalized kernel

Let $Z_a=\ker Q_a$ and $B_a=L_{a+1}/Q\mathcal D_a$. For the weights of Lemma 3 there is an exact sequence
$$
 0\to Z_b\to Z_a\longrightarrow\mathcal M_\delta
 \longrightarrow B_b\longrightarrow B_a\to0 .
\tag{16}
$$
The third arrow takes the coefficient in (10), and the fourth is $Y_0\mapsto[Q\mathcal E_\delta Y_0]$. The other maps are induced by inclusion. Indeed a zero class for the fourth arrow permits subtracting an element of $\mathcal D_b$ to obtain a solution in $Z_a$. Conversely (10) shows that the data of each such solution map to zero. It also shows that if $f\in L_{b+1}$ has a primitive in $\mathcal D_a$ then its class in $B_b$ comes from the fourth arrow. Surjectivity at the right follows by density of compact data and finite dimensionality. Thus the index drops by $\dim\mathcal M_\delta$. It is zero at $-1/2$ by the cokernel rule. This proves (4).

The same lemma shows $Z_\delta=Z_b$, since a nonzero critical coefficient has a nonzero limiting average after the critical weight is inserted, which is impossible in $L_\delta$. Off the roots the kernels are constant on each component: as the weight increases the kernel dimension cannot increase and the cokernel dimension cannot decrease, while the index stays fixed. In the middle component use $a=0$, where the only kernel is the normalized zero state by OpenAI, and the [absolute binary tails](BFSS-All-Size-Amplitude.md#8-total-bound-state-tail) show this state belongs to $L_a$ exactly for $a<9/2$. For all $a>0$ there can be no other kernel. This proves the assertions of Theorem 1, including (5) by the closed range bound. At $a=7/2$ a singular sequence from (3) stays singular after orthogonalization to $\Phi_N$, which belongs to $L_{7/2}$.

For a negative root $\delta$ the cokernel term lost between $B_b$ and $B_a$ in (16) counts whether the reflected kernel loses the normalized zero state at $-1-\delta$. It has dimension one at $\delta=-11/2$ and zero at every other negative root. Thus all the negative-root data are attained, except for a codimension-one condition at the indicated root. The data are free polynomials by Section 2. The meaning of the growth class is precisely the quotient of $Z_{\delta-\epsilon}$ by $Z_{\delta+\epsilon}$, for any sufficiently small $\epsilon>0$. These classifications exhaust the solutions belonging to some polynomially weighted $L^2$ space.

## 6. The missing linear combination

For $\delta=-11/2$ the fourth arrow of (16) pairs with $\Phi_N$. Its value up to a nonzero common constant is (6). To see this let $P$ be the indicated linear data, $U=\mathcal E_\delta P$, and let $\chi(r/L)$ equal one near zero and vanish past a fixed radius in the scaled variable. Then
$$
 \langle\Phi_N,Q U\rangle
   =-\lim_{L\to\infty}\langle\Phi_N,[Q,\chi(r/L)]U\rangle .
\tag{17}
$$
The left pairing exists by $Q U\in L_{b+1}$ and $\Phi_N\in L_{-b-1}$. Insert the [binary expansion](BFSS-Binary-Tails.md#theorem-1-expansion-in-the-physical-norm) on the derivative support. The omitted remainder has norm $o(L^{-9/2})$ there, the linear lift has norm $O(L^{11/2})$, and the derivative costs $O(L^{-1})$. Replacing the corrected linear lift by its scalar lift also makes a vanishing error by (11). At this root only binary partitions occur, with disjoint tubes. In each tube replace the physical radial unit vector by its center radial unit vector, and the radial argument by $R/L$. The error after projection tends to zero by the same first moments as in Section 4. The gradient of $r$ is the tuple $X/r$ in trace coordinates, so the center charge symbol on this direction is exactly $C_\pi(n)/\sqrt2$. The remaining radial power is $R^{8-9+1}=1$ and $\int\chi'(R/L)\,dR/L=-1$. This proves (6), with the common prefactor $-i/\sqrt2$ in (17).

The functional is nonzero even directly. The [free tail equation](BFSS-Three-Color-Source.md#3-three-free-constituents-and-the-source-on-a-labeled-pair) gives $B Y=9Y$ in a binary channel. Thus $B C_\pi(n)Y=-C_\pi(n)Y$ by (7), so $C_\pi(n)Y$ is itself a permitted linear datum of unit angular norm. The squared norm of the functional in (6) is therefore exactly
$$
 \sum_\pi |a_\pi|^2
   =1890\sqrt N\sum_{m=1}^{N-1}[m(N-m)]^{3/2}.
$$
This is also the coefficient of the divergent ninth moment of the bound state. In an arbitrary choice of zero-state phases the conjugates in (6) are necessary. The dimension statements follow from the binary series in Section 2 and (16). $\square$

[Checks](checks/check_bfss_weighted_charge.py) test the generating functions by two different permutation counts, index reflection, the linear loss and the weighted shell inequalities. The proofs use one spinor at a time. The simultaneous generalized kernel of all charges is a further intersection problem.
