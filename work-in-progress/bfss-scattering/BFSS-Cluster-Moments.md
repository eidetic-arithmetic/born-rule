# Spatial moments for BFSS scattering clusters

A normalizable cluster whose internal coordinates are comparable in size to the separation between clusters can invalidate a naive large-distance comparison. We obtain moment bounds for the threshold states at **all finite sizes** and for the entire two-body point space on a dense set of energy and rotation eigenvectors.

## Theorem 1. Bounds on internal states

Use the [relative undeformed operators in the cluster theorem](BFSS-Cluster-Thresholds.md#1-operator-and-channels). Write $r=|X|$ for Euclidean length and $w=1+r$.

* Every zero-energy vector of $H_N$, $2\le N<\infty$, has $w^\alpha\psi\in L^2$ for $0\le\alpha<9/2$.
* For $N=2$, every **positive** eigenvector in a fixed physical rotation type has $w^\alpha\psi\in L^2$ for every finite $\alpha\ge0$, also if the eigenvalue is embedded in the continuum in that type.
* For any $N$, a fixed-type eigenvector below that type's essential threshold has an exponential moment, $\exp(a r)\psi\in L^2$ for some $a>0$.

In particular each such vector has a finite first moment in norm, and
$$
\nabla\psi,\quad V_N^{1/2}\psi\in L^2 .
\tag{1}
$$
The same bounds hold for its supercharge images. Finite sums of fixed-type energy eigenvectors are dense in the pure point space at size two, by compact group decomposition. No uniform bound over their labels or energy is implied.

## 1. Zero modes and the annular estimate

By [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), Proposition 2.5, $\psi$ is a physical rotation singlet. By [the exterior constant in that type](BFSS-Infrared-Spectrum.md#theorem-2-exact-exterior-hardy-constant), for any $c<121/8$ we have
$$
\mathfrak q_N[F]\ge c\|F/r\|^2
\tag{2}
$$
on compactly supported singlet tests sufficiently far out.

If $H_N\psi=0$ then $Q_v\psi=0$. For a real bounded radial Lipschitz multiplier $f$ with bounded derivative the Clifford symbol gives
$$
\mathfrak q_N[f\psi]=\tfrac12\|\,|\nabla f|\psi\|^2.
$$
Indeed the real spinors $\gamma^i v$ are orthonormal by the Clifford relations. Take $(\alpha+1)^2/2<c<121/8$ in (2). Multiply $\min(r^{\alpha+1},M)$ by a fixed inner cutoff supported in this exterior and equal to one beyond twice the chosen radius. First add a smooth outer cutoff through radius $L$. Its derivative error in the charge norm is at most $CM\|\psi\|/L$, so (2) applies on taking $L\to\infty$ for fixed $M$. The inner cutoff error is independent of $M$ by the untruncated weight bound there. For the remaining factor the logarithmic derivative is at most $(\alpha+1)/r$. Thus
$$
\left(\sqrt c-\frac{\alpha+1}{\sqrt2}\right)\|(f/r)\psi\|\le C
$$
for the inner-cut truncated weight. Let $M\to\infty$ and include the bounded ball. The product identities follow also by smooth approximation in the charge domain.

The number $9/2$ is the borderline for an effective wave proportional to $|c|^{-9}$ in nine center dimensions. At size two the [absolute tail theorem](BFSS-Bound-State-Tail.md#theorem-1-absolute-tail-and-sharp-moment) establishes a nonzero tail of that form and logarithmic divergence at the endpoint.

## 2. The elementary below-threshold bound

Let $E<\nu_{N,\lambda}$ be an eigenvalue in the given type. The [exterior form estimate](BFSS-Cluster-Thresholds.md#4-the-exterior-lower-bound) gives $\mathfrak q_N[\phi]\ge(E+\delta)\|\phi\|^2$ on that type for some $\delta>0$ and sufficiently distant support. For a bounded real radial multiplier $f$ with bounded gradient,
$$
\mathfrak q_N[f\psi]-E\|f\psi\|^2=\tfrac12\|\,|\nabla f|\psi\|^2.
\tag{3}
$$
This follows by the eigenvector equation tested against $f^2\psi$. Take the inner cutoff above times $e^{a\min(r,M)}$. This preserves rotation type. For $a$ small absorb the derivative away from the cutoff into the exterior lower bound and pass to the limit. This proves the exponential assertion, including infinite thresholds.

## 3. Positive embedded levels for two colors

Here write $r$ for the largest singular value, comparable to $|X|$ by fixed factors. The [closed-sector estimate](BFSS-Open-Channels.md#4-confinement-and-a-closed-complement) already handles absent types. Fix a type with channels and let $H\psi=E\psi$ with $E>0$. Use the notation and estimates of [the radial block argument](BFSS-Two-Body-Scattering.md#1-localization-of-the-resolvent-difference) on a half-line beyond $R$. Put $f=\mathcal J^*\psi$, $g=(1-\mathcal J\mathcal J^*)\psi$. Then $f\in H^1$ and $g\in L^2$. We prove inductively for $l=0,1,\ldots$ that
$$
w^l f,\quad w^l f',\quad w^l g\in L^2 .
\tag{4}
$$
Weights on $f$ use the one-dimensional radial measure, and $w=1+r$.

**Closed components.** Write $T f=D_1 f'+D_0 f$ with $\|D_1\|\le C/w$, $\|D_0\|\le C/\sqrt w$. In the closed test space away from the endpoint the source for $H-E$ acting on $g$ is $-T f$. As in [the weighted closed-space proof](BFSS-Two-Body-Scattering.md#11-the-gain-from-the-closed-part), test with $m^2g$ where $m$ is a cutoff to sufficiently large $r$ times $\min(w^{l+1},M)$. On this exterior the closed form dominates $c\|w^{1/2}m g\|^2$ even after subtraction of $E$. The source costs at most
$$
C\big(\|w^l f\|+\|w^l f'\|\big)\|w^{1/2}m g\|
$$
and the gradient error at most $C_l\|w^l g\|^2$. The cutoff removes any jump at $R$. Thus
$$
w^{l+3/2}g\in L^2 .
\tag{5}
$$

**Open components.** The radial equation is
$$
-\tfrac12 f''-E f=a+b',\qquad
a=-V_P f-D_0^*g,\quad b=D_1^*g .
$$
Since $V_P=O(w^{-2})$, (4)–(5) give $w^{l+2}a,w^{l+2} b\in L^2$. Set $z=(f,f'+2b)$. It solves
$$
z'=\begin{pmatrix}0&1\\-2E&0\end{pmatrix}z+\binom{-2b}{-2a}
$$
in distributions, componentwise. The constant homogeneous evolution and its inverse are bounded since $E>0$. Undo this evolution. The new derivative is integrable at infinity by the weight, and its limiting vector must vanish by square integrability. Thus
$$
|z(r)|\le C_E\int_r^\infty(|a(t)|+|b(t)|)\,dt .
$$
For $l\ge0$ the tail integral maps $w^{-l-2}L^2$ into $w^{-l-1}L^2$. For example integrate the squared tail against $(w^{2l+3})'$ by parts for compact inputs and use Cauchy–Schwarz, then approximate. Hence $w^{l+1} f,w^{l+1} f'\in L^2$. This and (5) prove the induction step. The exclusion of a free oscillatory tail here depends on normalizability and would fail for a scattering state.

## 4. Derivatives for later use

More generally if $\psi$ is an eigenstate with $w^\alpha\psi\in L^2$ for some $\alpha\ge1/2$, (3) with ordinary cutoffs and $\|B_N(X)\|\le C r$ gives (1) by the kinetic and potential form formula and exhaustion. Also for any unit spinor $v$ and the truncated weight $f_M=\min(w^\alpha,M)$,
$$
\|f_M Q_v\psi\|\le\mathfrak q_N[f_M\psi]^{1/2}
 +2^{-1/2}\|\,|\nabla f_M|\psi\|.
$$
By (3) this is bounded uniformly, so every $Q_v\psi$ has the same moment. The supercharge commutes strongly with $H_N$ by the square identity and maps an eigenstate to an eigenstate or zero. Applying the derivative argument to this image gives (1) for it. The exponential variant uses the same bounded weight truncation. This completes the proof. $\square$
