# Finite signed clearing and transfer-pressure tests — 28 December 2026

**Jason Gray and Nick Etz · Eidetic Arithmetic.** Scoped research-draft continuation, with Gemini assistance credited in the underlying work. It is not a proof of a four-dimensional physical mass gap.

This note retains only independently separable mathematical ingredients of two new Wilson manuscripts. It gives their statements and finite or abstract proofs without assuming a continuum reconstruction, a spatial twist estimate, a growing-array bound, or a physical diffusion theorem. The source snapshots and scope are recorded below.

## 1. A signed packet law: deletion and footprint clearing

On a finite site set $\Lambda$, let $m(X)\ge1$ be an integer for every nonempty packet support $X$, with $h|X|\le m(X)$ for some $h>0$. Each configuration $u$ has flags $\Phi(u)$ and real weights $w_X(u)$, which vanish when $X$ contains no flag. Suppose for $U>1$ that
$$
\sup_{u,z}\sum_{X\ni z}|w_X(u)|e^{U m(X)}\le \epsilon\le1-e^{-h}.
$$
Let $Z_u(D)$ be the sum of products of packet weights over pairwise disjoint packet families avoiding $D$ and covering precisely the required flags $\Phi(u)\setminus D$. Empty families are allowed. Assume $Z_u(\varnothing)>0$. Put $R(u,D)=|Z_u(D)|/[Z_u(\varnothing)e^{h|D|}]$.

**Healthy deletion.** If $D$ contains no flag and $x\in D$, then
$$
Z_u(D)=Z_u(D\setminus\{x\})-
 \sum_{X\ni x,\,X\cap(D\setminus\{x\})=\varnothing} w_X(u)Z_u(D\cup X).
$$
Partition the families admitted after removing $x$ according to whether they have a packet covering $x$; disjointness makes that packet unique.

**Footprint clearing.** If $D$ contains a flag, choose a footprint $C$ and a new configuration $u'$ with strictly fewer flags in total, unchanged flags off $C$, and unchanged packet weights whose support avoids $C$. Then
$$
Z_u(D)=\sum_{\mathcal F}\left(\prod_{X\in\mathcal F}w_X(u)\right)
 Z_{u'}\left(D\cup C\cup\bigcup_{X\in\mathcal F}X\right),
$$
where the sum is over disjoint packet families $\mathcal F$ avoiding $D$, each meeting $C$, and covering the required flags in $C\setminus D$. This is the partition according to the full family meeting $C$. Assume $Z_{u'}(\varnothing)>0$ at each chosen step.

**Pathwise bound.** Start at $(u_0,D_0)$. At a healthy step, the two types of descendants are deletion of $x$ (no charge) and addition of a packet $X$ (charge $-(U-1)m(X)$). At a clearing step, charge
$$
\log\frac{Z_{u'}(\varnothing)}{Z_u(\varnothing)}
+(h+\epsilon)|C|-(U-1)\sum_{X\in\mathcal F}m(X).
$$
Use only terms with nonzero packet weights. If a valid clearing choice exists whenever needed, then $R(u_0,D_0)$ is at most the largest exponential of total charge along a terminating path. This statement permits negative intermediate partition sums.

*Proof.* Each step decreases lexicographically $(|\Phi|,|\Phi\setminus D|,|D|)$, so the recursion terminates; at $D=\varnothing$ or $\Phi=\varnothing$ the normalized ratio is at most one. Set $\widetilde w_X=|w_X|e^{Um(X)}$. On a healthy step normalization bounds $R$ by a sum of charged child ratios with coefficients $e^{-h}$ and $\widetilde w_X$, of total mass at most one. The clearing-step cardinality bound $|D'|-|D|\le |C|+\sum |X|$ gives the displayed charge. Choose a canonical anchor of each packet in $X\cap C$; disjoint packets have distinct anchors. For each subset of possible anchors, sum over the actual choices of packets independently to majorize the original disjoint families. Thus $\sum_{\mathcal F}\prod\widetilde w_X\le(1+\epsilon)^{|C|}\le e^{\epsilon|C|}$. After taking this factor into the charge, the clearing coefficients also have total mass at most one. Induction proves the maximum bound. No division by an intermediate restricted partition sum is used.

The accompanying finite example has six sites numbered from zero: 64 choices of flags and 64 deletions. All unrestricted sums are positive. Exactly **128** of the 4,096 restricted sums are negative, and 3,968 are positive. Negativity occurs precisely when site 1 is deleted, sites 0 and 2 are retained, site 0 is flagged and site 2 is not flagged. For just flag 0 and deletion 1 the sum is $0.002-0.005=-3/1000$. The fresh exact checker also tests all 12,288 one-site deletion/clearing identities. This corrects the numerical count in the source's original verification paragraph; it does not supply an estimate on a Wilson configuration.

## 2. Cylinder–torus variational identity

For a finite real symmetric positive semidefinite transfer matrix $T$ with operator norm one, assume a unique positive normalized ground vector $\phi$, and let $K=T^{s/2}$ be entrywise nonnegative. Write $Z=\operatorname{Tr}(T^s)$, $W=\log Z$, and define probabilities
$$
p_{\rm cyl}(x,y)=\phi_x\phi_yK_{xy},\qquad
p_{\rm tor}(x,y)=K_{xy}^2/Z.
$$
With the usual zero-support conventions for relative entropy,
$$
W=I(p_{\rm cyl})+D(p_{\rm cyl}\Vert p_{\rm tor})
 =\inf_{p=p^{\mathsf T}}\{I(p)+D(p\Vert p_{\rm tor})\}.
$$
The unique minimizer is $p_{\rm cyl}$.

*Proof.* The cylinder marginals equal $\phi^2$, and $p_{\rm cyl}^2=Z(\phi_x^2\phi_y^2)p_{\rm tor}$ on its support. Logarithm cancellation gives equality. For any symmetric joint probability $p$, let $r_x$ be the square root of its marginal. The difference between the objective and $W$ is $2\sum_{x,y}p(x,y)\log[p(x,y)/(r_xr_yK_{xy})]$. By the log-sum inequality it is at least $-2\log\langle r,Kr\rangle\ge0$. Equality requires the positive ground vector and equality in the log-sum inequality. The same argument applies to a symmetric nonnegative Hilbert–Schmidt kernel on a general measure space when the stated probability and entropy expressions are well defined.

## 3. Conditional trace-pressure decay from a single hypercontractive bound

Let $P_t$ be a reversible Markov semigroup with stationary probability measure $\pi$, symmetric nonnegative density $p_t(x,y)$, and finite heat trace at the indicated times. Define $W(s)=\log\|P_{s/2}\|_{\rm HS}^2$. **If** for some $t_0>0$ and $q>2$, $\|P_{t_0}\|_{2\to q}\le1$, then
$$
W(s+2mt_0)\le(2/q)^m W(s)\qquad(m=0,1,\dots).
$$
Self-adjointness gives the dual $q'\to2$ bound, where $1/q+1/q'=1$. A Markov row has norm one in $L^1(\pi)$. Interpolating the row norm with $L^2$ gives
$$
\|p_{t+t_0}(x,\cdot)\|_2^2
 \le \|p_t(x,\cdot)\|_{q'}^2
 \le \big(\|p_t(x,\cdot)\|_2^2\big)^{2/q}.
$$
Integrate and apply Jensen to the concave power $2/q$, then take logs and iterate. If the usual log-Sobolev inequality implies the hypercontractive schedule $q=1+e^{2\rho t_0}$, this also gives $W(s)\le 2W(s_0)/(1+e^{\rho(s-s_0)})$ for $s\ge s_0>0$. These are abstract heat-trace estimates; a uniform hypercontractive or log-Sobolev bound for the desired physical Wilson family has not been supplied here.

## 4. Finite two- and three-slice information bounds

Take a finite real symmetric positive semidefinite matrix $T$, $\|T\|=1$, and integers $0<s<L/2$; $L$ is the even period. Assume the indicated cyclic slice products define nonnegative normalized joint probabilities (entrywise nonnegative $T$ suffices). Put $W(j)=\log\operatorname{Tr}(T^j)$. Then
$$
I(X_0;X_s)\le W(2s)+2[W(L-s)-W(L)],
$$
$$
I(X_0;X_{-s},X_s)\le2W(2s)+2[W(L-2s)-W(L)].
$$
For two slices their density is $T^s_{xy}T^{L-s}_{xy}/\operatorname{Tr}(T^L)$. Compare it by relative entropy to the independent product with each marginal proportional to the diagonal of $T^{L-s}$, and bound the relative entropy by the log of the second moment of the likelihood ratio. Positive semidefiniteness bounds $|T^k_{xy}|^2\le T^k_{xx}T^k_{yy}$. Summing leaves $\operatorname{Tr}(T^{2s})$, giving the first inequality. For three slices the density is $T^s_{x,z}T^s_{z,y}T^{L-2s}_{x,y}/\operatorname{Tr}(T^L)$. The comparison distribution is the product of the normalized $T^{2s}$ diagonal at $z$ and two normalized $T^{L-2s}$ diagonals at $x,y$. The PSD bound for $T^{L-2s}$ cancels both outside denominators; summing squares of $T^s$ at fixed $z$ cancels the middle denominator and leaves $\operatorname{Tr}(T^{2s})$. The normalization factors give the second bound. At zero diagonal entries the corresponding row vanishes, so these sums use only the positive support.

A numerical two-state diagnostic (second eigenvalue 0.7208, $s=1,L=60$) gives $I(X_0;X_{-s},X_s)/W(2s)\simeq1.04205246$. This is evidence against simply replacing the coefficient two in the leading term by one at that large period. The abstract inequalities do not by themselves give a thermodynamic estimate with a physical gap.

## Verification, provenance and limitations

The mathematical source manuscripts are Markdown. This is a scoped derivative of the following exact source editions, not an export of either manuscript. The original file hashes and sections identify the research inputs:

- **Wilson-twist-clearing.md**, commit d20443906189ac72ac4a08d2c0f5392e000a9a9f, blob c706389995890e60aecf5822a29efdeaf7094ecc, §1 parts 1–3. The numerical count is corrected; the counting argument explicitly sums over packet choices as well as anchors. Part 4 and all spatial-vortex/continuum estimates are excluded.
- **Wilson-crossover-walls.md**, commit f2fa1f2924d1f0dc603ccb52a499f285e1df02c9, blob 929dff91786c21d04bd8f32334aafb17c4d66189, §2 Theorem 3(1), trace inequalities of Theorem 4, and finite real symmetric instance of Theorem 5(1). The continuum/gluing, finite-box contraction, diffusion spectrum and RG assertions are excluded; the interior-edge/boundary-edge convention of the diffusion model requires further checking.
- Both source blobs were read at Math pin 974275704e348b5d901d7d20628452d1b70ad757. The present note restates the separable proofs and narrows the claims; it is not byte-identical to either source. No full new Lean or analytic replay is asserted.

Run the independent pure JavaScript diagnostic `node checks/check_finite_clearing_and_pressure.js` from this folder (Node.js or compatible JavaScript runtime). The signed calculation uses integer numerators with exact denominator powers. The information diagnostic uses floating-point arithmetic, and tested 20,691 two-slice and 20,691 three-slice comparisons and 1,980 cylinder–torus equalities. It is not a formal proof. The full spatial-twist, continuum ultraviolet, physical mass-gap, slow-mode and thermodynamic pressure conclusions remain outside this release.
