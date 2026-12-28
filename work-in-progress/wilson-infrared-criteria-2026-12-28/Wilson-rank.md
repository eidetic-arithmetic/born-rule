# Replacing the remaining Wilson crossing by finitely many nonnegative channels

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the proof, independent review and tests. Use [the homogeneous marked push](Wilson-surface.md#2-the-disjoint-variables-and-norms), including §7 there, and [the subpower estimate for fresh nonlinear terms](Wilson-surface-rates.md#3-a-smaller-cost-for-nonlinear-terms-on-the-fixed-run) on that same funded run. We change a whole neighborhood of the middle of a cell. The endpoint is a Gram matrix of finitely many nonnegative half-cell functions. In particular it transmits neither a continuous spatial layer nor continuous spins from a temporal Schur complement. The number of channels is still large.

## 1. The bound

Let $A$ be the number of spatial sites, $b=\widehat\beta_N$, $a=a_N$, $B=\lceil(\log b)^2\rceil$ and $\beta\asymp b$ the ordinary coefficient. Use the fixed physical tori, group hypotheses, fixed even $r$, and separated copies of Wilson surface, with $d$ steps per cell and $d$ even. The temporal circumference is $rd$ and $2q\le d$ for every sufficiently fine mesh with $q$ as below. In particular $r=2$ works whenever the site period is a multiple of four, as on the supported tori. Let $K$ be the ordinary Wilson transfer with half spatial weights. There is a positive semidefinite cell $W_*$ of the form
$$
 W_* = \sum_{j=1}^R f_j\otimes f_j,\qquad f_j\ge0,\qquad
 \log R\le \frac{C A}{(\log b)^2}.                       \tag{1}
$$
Section 8 sharpens the logarithmic count in (1) to $C A(\log\log b)^4/(\log b)^3$. [Thermal consequences](Wilson-rank-entropy.md#1-entropy-and-energy) include a bound on the full entropy and a two-way comparison of weighted destination counts. The functions are given by half-cell integrals. The full change is inside $2q$ steps, $q=\lfloor c(\log b)^3\rfloor$, for a small fixed $c>0$. There is a positive semidefinite path from $K^d$ to $W_*$ with
$$
 \int_0^1\left\|\frac d{du}\frac{W(u)}{\|W(u)\|_r}\right\|_r du
      =O(a^\sigma),\qquad 0<\sigma<2/5.                          \tag{2}
$$
Both estimates hold on the original funded run. The spatial degrees of freedom in the long paths of a temporal elimination are important here. Merely reducing the number of temporal spins gives no finite rank assertion.

In particular, on tori admitting both constructions, the normalized temporal Schur endpoint and the normalized endpoint here are within $O(a^\sigma)$ by the triangle inequality through the common homogeneous cell. For $r=32$ the remaining test can use the finite matrix
$$
       M_{ij}=\int f_i f_j,\qquad
       t_* = \left(\operatorname{Tr} M^{32}/\|M\|_{\rm op}^{32}-1\right)^{1/32}.
                                                                    \tag{3}
$$
An upper bound $2/3$ with any fixed positive margin passes to the homogeneous cell on sufficiently fine meshes. Indeed the normalized top eigenvalue is $(1+t_*^{32})^{-1/32}$ and changes by at most (2). Equivalently one can use the test on the matrix built by gluing two half cells. Without a strict upper bound, (1)–(2) still give $\sum_{j>R}s_j(K^d)^r/\operatorname{Tr}K^{dr}=O(a^{r\sigma})$ by best rank approximation in Schatten norm. They give $\log(\operatorname{Tr}K^{dr}/\|K^d\|_{\rm op}^r)\le\log R+O(a^{r\sigma})$ by summing the other $R$ terms. Neither bound proves the required strictness in (3). As for the temporal elimination, a use on auxiliary rectangles would need the corresponding marked estimates there.

The proof has three steps. On each box we integrate its entire gauge field conditional on its boundary. A time-symmetric Gaussian calculation replaces transmission through the interior by comparatively few linear functions of the boundary. A polynomial approximation and an independent smoothing of each occurrence of each common wall link make the transmission finite. To pay for boxes larger than $B$, we expand the relative error in products of boundary loops rooted at a common site.

## 2. Box integrals and their analytic estimate

Partition each spatial circle into intervals of integer lengths between $q$ and $2q$, with adjacent closed intervals sharing their common endpoint. Form closed rectangular boxes $D=C\times[-q,q]$ on the slab, with $C$ a spatial rectangle. Assign every plaquette in the slab to its containing boxes with weight reciprocal to their number, with an additional factor $1/2$ for spatial faces at the two ends of the slab. Ordinary factors outside supply the other half weights. Thus every plaquette not contained in the boundary of a box has coefficient one there in units of $\beta$. Every link outside the tangential boundary links of a box and belonging to that box occurs in no other box. The interiors can be integrated independently given the common boundary links.

Use a boundary tree rooted at a corner of the middle spatial wall, invariant under reflection. Paths to half-boundary sites stay in that half, including the middle wall. We require the following bound on the union of the paths to **any** $k$ chosen vertices:
$$
                      \text{total number of edges}\le C q k^{2/3}.   \tag{a}
$$
To construct it, stratify the boundary of the two half boxes by open faces of dimensions zero to three, omitting the interior of the middle spatial slice. On the one-skeleton take a tree on the middle spatial cube edges, attach all vertical corner lines, then attach the interiors of the top and bottom spatial edges by chains from one end. This costs $O(q)$ edges. In each remaining open stratum use a rectangular tree rooted at its low corner, attaching that corner by one edge to a lower dimensional stratum. Use reflected time coordinates in the lower half and identical choices under reflection. There are boundedly many strata, and descending the dimensions gives the path condition.

Here is a rectangular tree in dimension at most three. Bisect each nontrivial coordinate interval into disjoint low and high subintervals of nearly equal cardinality. Use the recursive trees of the children. Attach each child other than the all-low child by a single edge from its minimum corner, decreasing the first high coordinate by one. This leads to the child with that coordinate low. Paths from the parent minimum to points on each coordinate ray are straight, inductively. Consequently the connections between child minima use at most $C$ times the parent side length in total, since the attachment site lies on such a ray from the preceding child minimum. The paths to $k$ sites use connections in at most $\min(k,2^{3j})$ parent rectangles at level $j$ there. Summing $Cq2^{-j}\min(k,2^{3j})$ up to the singleton scale proves (a), including the bounded number of additional entry sites at lower dimensional strata.

Attach interior vertices by vertical chains from the bottom, ending just short of the top. In tree gauge, all boundary variables are read from the boundary alone. Write $Z_D$ for the exact integral over free interior links, including the assigned boundary terms. Free non-tree links have product Haar reference by conditioning on the tree links, rotating and then forgetting their Haar variables. The tree-gauged boundary links are closed walks based at the root, each of length $O(q)$.

Write $X$ for logs of non-tree boundary links, in orthonormal real Lie coordinates, including a separate color index. Set $Q(X)$ equal to the minimum of the quadratic action
$$
                   \tfrac12\sum_p w_p\|(d_1 U)_p\|^2
$$
over free interior Lie variables with this boundary, zero values on tree links, and the weights just specified. Here $d_1$ is linear curl. In the minimization the interior tree condition can be replaced by any linear gauge fixing for vertex potentials zero on the boundary. Use $P$ for a polynomial in $1+q$, allowed to change in estimates. For $\delta=1/100$, put $r_0=b^{-1/2+\delta}$. There is a positive scalar $c_D$ independent of $X$ such that, on the complex polydisk of coordinate radii $3r_0$,
$$
       Z_D(X)=c_D e^{-\beta Q(X)}(1+E_D(X)),\qquad
                  |E_D(X)|\le P b^{-1/2+3\delta}.                 \tag{4}
$$
Quadratics are extended bilinearly. The statement uses the entire true integral at the specified boundary.

Here are details of uniformity in the dimension. In tree gauge each link is a closed walk of length $O(q)$ in the box. Commuting coordinate steps and canceling backtracks fills it with $O(q^2)$ plaquettes inside the box. For example, replace the successive root paths by the coordinate-ordered paths using one elementary square at each commutation, retaining the same order along each individual axis. The unitary product estimate bounds every real link chord by $P$ times the square root of the full action. The additive version gives the same estimate for linear curl. Thus the interior Hessian $H$ of the quadratic form in free non-tree coordinates has spectrum between $P^{-1}$ and $P$, and the minimizing coordinates $y_*(X)$ have size $P r_0$ on the polydisk. All Euclidean dimensions here are $O(q^4)$.

For complex boundary values the real part of the action is bounded below by half its value with zero boundary logs and real interior links, minus $P r_0^2$. In fact the analytic extension of the face deficit is the bilinear square of the real matrix displacement divided by two, and each displacement changes by $O(r_0)$ on changing the boundary. Use the ball of radius $\rho=b^{-1/2+2\delta}$ in the interior tree-gauge log coordinates. Its complement, including regions outside the identity chart, costs at most $\exp(-\beta\rho^2/P)$ by the real chord estimate. Within the chart the holomorphic action differs from its quadratic Taylor part by $O(P(\|y\|+\|X\|)^3)$, by bounded incidence and the fixed exponential chart. Translate the integration ball to $y_*+\{v\text{ real}:\|v\|\le\rho\}$. Along the swept boundary the real part of the quadratic form is at least $\rho^2/P$ after enlarging $P$, since $\|y_*\|\le P r_0$. The cubic error is smaller. Stokes' formula costs at most $\exp(P-\beta\rho^2/P)$ there, including the volume density and area. The real Haar density divided by its value at zero is $1+O(P(\|y\|+\|X\|)^2)$ on this chart, also on its small complex extension, by inversion symmetry.

After translation the quadratic is $Q(X)+\langle v,Hv\rangle/2$. The Gaussian normalization times the Haar density at zero is $c_D$, with $|\log c_D|\le P\log b$. Even after division by $|c_D e^{-\beta Q(X)}|$ all discarded errors are smaller than every power of $b^{-1}$ since $\beta\rho^2/P\gg P\beta r_0^2+P\log b$. The cubic error in the exponent is small even on the full ball since $\beta P\rho^3=O(P b^{-1/2+6\delta})$. The exponential of the cubic error differs from one by at most $C\beta P(\|v\|+P r_0)^3$ on the ball. The real Gaussian third moment is $O(P\beta^{-3/2})$, proving (4). This is the elementary Gaussian calculation of [Wilson driven §§2–3](Wilson-driven.md#2-coordinates-seen-by-the-exterior) with the additional translation to complex boundary data.

## 3. How many linear functions cross the box?

Let $X_\pm$ denote the two half boundaries, reflected to the same half, each including the middle spatial wall $X_0$. There are a quadratic $D_+$ and a linear map $F$, of polynomial operator norm, such that
$$
        Q(X)=D_+(X_-)+D_+(X_+)-\langle F(X_-),F(X_+)\rangle .       \tag{5}
$$
Both are color independent, tensoring the spatial formulas with the identity on colors. For $1\le s\le q$ there is an orthogonal projection $P_s$ on the target of $F$, also color independent, with
$$
       \operatorname{rank} P_s\le C(q^2 s+s^3),\qquad
       \|(1-P_s)F\|\le P e^{-c_1s}.                               \tag{6}
$$
For two thresholds the larger projection can include the smaller by taking the sum of the subspaces.

We give the calculation. Work on a spatial rectangle with vertices $0,\ldots,n_i$ in direction $i$. Let $V$ be the real vector space of spatial edges not tangential to its boundary. Let $d_0$ be the gradient of functions zero on the boundary and $d_1$ the curl on spatial edges extended by zero on the boundary. Put $T=\ker d_0^*$ and let $P_T$ be the orthogonal projection onto $T$. At each internal time, use the free vertex potentials to put the spatial interior variables $x_t$ in $T$. This fixes the gauge since $d_0$ is injective. Minimizing over the temporal links at interior spatial sites removes the gradient part of each temporal difference, independently on every time step. At the two ends only the transverse projection of the interior spatial data enters this difference. Boundary-only faces and the spatial costs at the ends contribute one-sided terms.

Consequently the remaining quadratic minimization has the following terms in the upper half, plus their reflections:
$$
 \frac12\sum_{t=0}^{q-1}\|x_{t+1}-x_t-j_t\|^2
 +\sum_{t=0}^{q-1}\nu_t
  \big(\tfrac12\langle x_t,L x_t\rangle-\langle h_t,x_t\rangle\big),
 \qquad L=d_1^*d_1|_T,\quad\nu_0=1/2,\quad\nu_{t>0}=1 .
$$
Here $x_q$ is prescribed. Before projecting by $P_T$, $j_t$ is the gradient of the temporal wall data extended by zero and restricted to $V$, with the sign set by the orientation. Before projection $h_t$ is the negative curl adjoint applied to the curl of the spatial wall extension by zero. Both unprojected arrays are supported within one lattice spacing of the spatial walls. This follows directly by expanding the squares. The two copies of $h_0$ use the same middle wall.

In an eigenmode of $L$ with eigenvalue $\lambda$, let $\cosh\omega=1+\lambda/2$. The solution on a half with value one at zero, zero at $q$ and zero sources is
$$
        r_t=\sinh((q-t)\omega)/\sinh(q\omega)\le e^{-t\omega}.
$$
After minimizing the internal times the linear coefficient of $-x_0$ in that half is
$$
        u=r_{q-1}x_q+\sum_{t=0}^{q-1}
               (\nu_t r_t h_t+(r_{t+1}-r_t)j_t).
$$
This follows by varying $x_0$ along $r_t$ and summing the homogeneous difference equation by parts. The Hessian $D$ at zero for the sum of the two halves is at least $2/q$ by Cauchy–Schwarz along the chains with zero endpoints at $\pm q$. Completing the last square gives (5) with $F=D^{-1/2}u$, absorbing the two one-sided squares into $D_+$. All norms used are polynomial, as follows also from the temporal Dirichlet bound.

For the spatial eigenvectors use the relative form Laplacian $d_0 d_0^*+d_1^*d_1$ on $V$. Its restriction to $T$ is $L$. In component $i$ the product basis uses the cosine of $\pi k_i(x_i+1/2)/n_i$ on the edge centers and sines of $\pi k_j x_j/n_j$ in the two other coordinates. Here $0\le k_i<n_i$ and $1\le k_j<n_j$ for $j\ne i$. Indeed each one-dimensional difference takes the sine basis on interior vertices to the indicated cosine basis on edges with factor $2\sin(\pi k_i/(2n_i))$, up to sign, with the constant edge mode orthogonal to the range. The mixed terms cancel between gradient-divergence and curl-adjoint-curl, giving eigenvalue $4\sum_i\sin^2(\pi k_i/(2n_i))$. At each triple project away the gradient direction, which stays in that triple. When a frequency is zero only the component in that coordinate can occur. Every present triple has at least two positive frequencies. In particular $\omega\ge c|k|/q\ge c'(1+|k'|)/q$ for any two tangential indices $k'$ of that triple.

Split each unprojected wall source into its six possible normal directions and the bounded number of normal layers, assigning overlaps once. For one such array take the product basis in only the two tangential variables, in the appropriate sine or cosine convention for that component. A tangential coefficient at frequency $k'$ reaches only triples with those tangential indices, even after the transverse projection. Keep its full image in $F$ if $t(1+|k'|)\le s q$. The other entries have operator cost at most $P e^{-c_1s}$ by the bounds on $r_t,r_{t+1}$, summing polynomially many entries. For the end data keep the modes $|k|\le C s$ with the same error. The span of all kept images has dimension at most
$$
      C s^3+C\sum_{|k'|\le Cq}\min(q,1+s q/(1+|k'|))
          \le C(s^3+q^2s).
$$
Orthogonal projection onto this span proves (6). In particular a wall at every time does not require retaining a full space-time wall of variables at the cut.

## 4. A finite positive kernel, including the middle walls

Set $l=\log b$, $v=\log\log b$, $T_b=b^{-1/2}\exp(2v^2)$ and $s_0=C_0 v^2$. Take successive doublings of $s_0$ through the first threshold $S\ge C_2 l$, where $C_0,C_2$ are sufficiently large constants. At each threshold use the span of all the projections in (6) through that threshold. Denote this nested projection by $P_s$ again. Its dimension is $O(q^2s)$ by geometric summation and $\|(1-P_s)F\|\le e^{-c_2s}$ with $c_2>0$. Take $C_2$ so that the last bound at $S$ is at most $b^{-20}$. Replace $F$ in (5) by $P_S F$ and call this quadratic $Q_2$. It has an unambiguous extension to two different middle wall inputs by the half formula (5). The frames used on each half are always based at the **same root vertex**. Multiply each half factor by the indicator that all its gauged boundary logs exist in the small chart and have Euclidean color norm at most $T_b$ per link.

Inside these cutoffs consider $c_D\exp(-\beta Q_2)$. It is a positive kernel of the two half inputs. Its mixed factors are $\exp(\langle z_-,z_+\rangle)$ for each of
$$
     z=\sqrt\beta P_{s_0}F,\qquad
     z=\sqrt\beta(P_{2s}-P_s)F\quad (s_0\le s<S)
$$
at the doubling thresholds. For the first vector use the norm bound $C=e^{3v^2}$ and degree $M=\lceil e^{10v^2}\rceil$. For the successive differences use $C=e^{-c_2s/2}$ and $M=\lceil K_1(l/s)^3\rceil$ with a large fixed $K_1$ specified in §6. The bounds on the projections and a large enough $C_0$ give those norm bounds. For each vector of dimension $m>0$ replace its exponential by
$$
      e^{-m C^2}\sum_{k=0}^M \frac{(m C^2+\langle z_-,z_+\rangle)^k}{k!}.
                                                                    \tag{7}
$$
The ratio to the original exponential is between zero and one since the shifted argument is between zero and $2m C^2$. For the first vector the relative error is at most $\exp(-l^{10})$ by the Poisson upper tail $(2em C^2/(M+1))^{M+1}$. Section 6 prices the errors for the successive differences. Every summand has a Gram representation by nonnegative features because
$$
 C^2+zz'=\tfrac12[(C+z)(C+z')+(C-z)(C-z')]
$$
coordinatewise. The logarithm of the number of features needed is at most
$$
       C' q^2\left(v^4+\sum_{s<S}s\log(2+K_1(l/s)^3)\right)\le C' q^2 l ,
$$
by grouping equal monomials in the $2m$ half features and summing a geometric series with a linear factor. The kernel itself is conjugation invariant despite this choice of basis. The two sides rotate by the common adjoint action on each color. The cutoffs and projections respect it.

We still have common, continuously valued spatial wall links at time zero. For each occurrence of such a link $U$ in **each half of each box**, convolve that half in this link with the probability kernel
$$
 k_H(U,V)=c_H\left(\frac{1+\langle U,V\rangle}{2}\right)^H,
                  \qquad H=\lceil b^{30}\rceil,                  \tag{8}
$$
using probability Haar for $V$ and the normalized real Hilbert–Schmidt product. Convolve all occurrences independently before identifying the original $U$'s. This preserves the Gram representation and nonnegativity. The kernel is bi-invariant under simultaneous left and right translations of its arguments, $c_H\le C H^{\dim G/2}$ by a Haar ball, and its mass outside $\|U-V\|\le b^{-10}$ is at most $\exp(-c_3 b^{10})$. Call the resulting boundary function $Z_{*,D}$. It is gauge invariant since the auxiliary links transform with the same endpoint gauges and the rooted half frames still have their common adjoint action.

Use $Z_{*,D}$ in place of $Z_D$ in every box. In each half the only remaining dependence on a shared link $U$ is polynomial of degree at most $H$ times the bounded incidence count. Thus all middle wall integrations have exact positive cubatures of at most $(1+H)^{C'}$ nodes per link. Indeed the vector of Haar moments of the real monomials up to twice the maximal half degree lies in the convex hull of its compact evaluation set, so use the elementary finite-dimensional convex hull theorem. There are $O(A/q)$ middle wall links. All other boundary links belong to separate halves and are integrated within those halves. With $O(A/q^3)$ boxes, the total logarithmic count is
$$
            O((A/q)l+(A/q^3)q^2 l)=O(A/l^2).
$$
Positive quadrature weights can be split equally into square roots in the halves, as can $c_D$. Including the ordinary outer transfers proves (1). Before cubature the construction is an exact invariant integral. Cubature is used only for the endpoint's finite decomposition.

For $0\le u\le1$ use $(1-u)Z_D+u Z_{*,D}$ independently in each box. Given the common middle wall, $Z_D$ itself is a Gram kernel in the two sides, by gluing the original box integral through the middle interior spatial links and splitting the middle spatial costs equally. The new kernel is Gram by construction, also at fixed middle wall. Products and positive integration over the common middle wall preserve positivity, as do the remaining integrations within each half. This proves the required positivity of $W(u)$ and identifies both endpoints.

## 5. Analyticity is needed only for a surrogate of the error

Put $F_D^*=Z_{*,D}/Z_D-1$. We claim
$$
  |F_D^*|\le 2\quad\text{everywhere},\qquad
  F_D^*=J_D(X)+O(\exp(-l^9))\quad\text{on a healthy whole box},   \tag{9}
$$
where $J_D$ is analytic near zero, with Taylor coefficients priced in §6. Healthy means no incident flags at the sites of the box, with the original threshold $\tau=b^{-1/2}\exp(v^2)$. The bounds below allow a fixed multiplicative constant in $T_b$ for the **estimates**, keeping the actual cutoff as defined.

To define $J_D$, work in the tree frame of the unperturbed boundary. Real gauge covariance of (8) permits writing $V=\eta U$ with a fixed distribution of $\eta$ independent of $U$ in that frame. Retain only noises with $\|\eta-I\|\le b^{-10}$, without renormalizing. Recompute the two half tree frames with their individual perturbed links. Omit the cutoffs and replace the first vector's polynomial (7) by its original exponential, keeping the other polynomials. Average on these noises, divide by $Z_D(X)$ and subtract one. This defines $J_D$, using the analytic exponentials, matrix products, inverses and local logs in the same formula for complex $X$. The perturbed frame paths involve only the original tree links and their perturbations. Each original tree link in this frame is the identity. The two lists of perturbed boundary logs consequently differ from the corresponding original $X_\pm$ by at most $P b^{-10}$ throughout the polydisk. The uniform estimate follows by multiplying $O(q)$ matrices near identity on each tree path and using the local analytic logarithm. Even the looser bound $P r_0$ for their total size tends to zero.

With the original unperturbed $X$ the replacement $Q\to Q_2$ costs at most $P b^{-40}r_0^2$ by orthogonality and (6). Perturbing the two lists separately in $Q_2$ costs at most $P b^{-10}$ by the polynomial norm estimates. The relative exponential error is bounded by $P b^{-9}$ after multiplication by $\beta$. Together with (4) this proves that for every retained noise realization $\eta$,
$$
           U_\eta(X)=c_D\exp(-\beta Q_2(X_\pm^\eta))/Z_D(X)
           =1+O(b^{-2/5})
$$
on the polydisk, with the superscript denoting the perturbed lists. The function $J_D$ averages $U_\eta$ times the successive difference ratios from (7) and then subtracts one. It is invariant under simultaneous conjugation on the real slice near zero by the noise distribution and (5).

On a healthy box every rooted boundary loop has chord at most $P\tau$, by the same box filling as in §2. Thus all retained noises satisfy the cutoffs. The first vector's approximation (7), the upper bound one for the other ratios and the preceding bound on $U_\eta$ give the asserted error in (9) for these noises. For any real data, if even one retained pair of perturbations passes both cutoffs, the original tree-gauged links have chords $\le T_b+P b^{-10}$ by the tree paths and unitarity. Their logs are in the polydisk. Positivity of the real untruncated integrand now bounds the ratio from all passing retained perturbations by $1+O(b^{-2/5})$, using (7). If no such pair exists the retained contribution is zero. Finally the discarded noise event costs at most $P\exp(-c_3 b^{10})$. The numerator there is bounded by $\exp(P\beta+P\log b)$ using the cutoffs, (7) and the norms in (5), while $Z_D\ge\exp(-P\beta)$ globally by compactness. This proves both bounds in (9), without requiring a comparison of actions on exceptional gauge fields.

## 6. Paying for the larger boxes

We prove the initial marked estimates for $\prod_D(1+u F_D^*)$ uniformly on $|u|\le2$. Use one square-free tag per box per copy, anchored at its middle wall root. The simple conditional identity is exact before estimating anything. The factors use only boundary data, so integrating all box interiors in the original law with these factors gives precisely the interpolated box integrals, including after gluing arbitrary copies. The auxiliary masks in the following price calculation are reassembled before using this identity.

A degree $k>0$ boundary monomial uses at most $k$ rooted tree loops. Take as support the union of their traversed sites including the root, with just the root for the constant. By (a), covering a traversal of this connected graph in runs of length $B$ gives
$$
                m(X)\le C'(1+k+q k^{2/3}/B).
$$
For a scalar power series use the absolute sum of its coordinate coefficients with the weights $2^k T_b^k\exp(100m(X))$. These weights are submultiplicative because the supports share the root. For clarity, multiplication by the scalar one can always be taken at cost one. On the polydisk of radii $R$, a supremum $D'$ gives by Cauchy the following bound for the sum.
$$
        C D'\sum_{k\ge0}(P T_b/R)^k\exp(C' q k^{2/3}/B).
                                                                    \tag{10}
$$
This prices even a separate monomial per ordered list of coordinates. For $R=r_0$ choose $c$ in $q=\lfloor c l^3\rfloor$ small enough that $C' q/B\le\delta l/4$. The series then costs a constant, using $k^{2/3}\le k$ for $k\ge1$. This prices $U_\eta-1$ at $O(b^{-2/5})$.

For a successive difference at threshold $s$ write $w=m C^2+\langle z_-,z_+\rangle$ with its perturbed lists and put
$$
                R_s=b^{-1/2}\exp(c_6 s),\qquad
           V_s=e^{-w}\sum_{k=0}^M w^k/k!-1.
$$
Choose $0<c_6<c_2/4$ small enough that $R_s\le r_0$ for every threshold used. Take $C_0$ large enough that $P T_b/R_s\le e^{-c_6s/2}$ and $\sqrt\beta P(R_s+b^{-10})e^{-c_2s}\le e^{-c_2s/2}$. On this smaller polydisk the perturbed logs are bounded by $P(R_s+b^{-10})$, so $|w|\le e^{-c_2s/2}$ eventually, including the $m C^2$ shift. The Taylor remainder gives $|V_s|\le C' e^{-c_7 s(M+1)}$ for some $c_7>0$. In (10) use
$$
       C' q k^{2/3}/B-c_6 s k/4\le C'' l^3/s^2
$$
by maximizing in $k$. The absolute weighted sum for $V_s$ is at most
$$
           C'\exp(-c_7 s(M+1)+C'' l^3/s^2)\le b^{-3}
$$
for a sufficiently large fixed $K_1$, since $s\le 2C_2 l$. This use of (a) permits a bounded degree for each group with $s$ a fixed fraction of $l$.

By submultiplicativity the weighted sum for $U_\eta\prod_s(1+V_s)-1$ is $O(b^{-2/5})$ uniformly, expanding the product over the selected nonconstant corrections. Averaging and allowing the discarded noise mass times the scalar one gives the same bound for $J_D$. Truncate through degree $\lfloor l^5\rfloor$. The extra $2^k$ in the price gives a discarded supremum at most $C 2^{-\lfloor l^5\rfloor}$ on $|X_j|\le T_b$.

Keep together terms having the same list of degrees **per boundary link**, so each is invariant under simultaneous conjugation. This follows by scaling individual link logarithms by separate scalar parameters in the invariance identity of §5 and comparing coefficients. Use the rough representative of each term on its own healthy support, additionally setting it to zero unless each required log exists in the chart and has color norm $\le T_b$. These conditions use only links in the support and final flags there. They hold identically on the healthy whole box. The additional cutoff matters since a healthy loop support need not contain its filling.

Put the difference between $F_D^*$ and this finite sum on the healthy whole box in one last rough entry there. By (9) and the omitted Taylor tail the price is still smaller than every negative power of $b$, since the cover of a whole box has size $O((1+q/B)^4)=O(l^4)$. Multiplication by $u$ and by the tag weight $e$ is harmless. Root multiplicity is bounded. This gives total initial rough price $O(b^{-2/5})$ and zero initial regular price.

On the complementary event use one correction per box of bounded supremum, equal to $F_D^*$ minus the above sum there and zero on the healthy box. Include its tag and $u$. In the full gas multiply by one plus each correction and group connected components of intersecting selected supports exactly as in [Wilson surface §5](Wilson-surface.md#5-scalar-extraction-and-iteration). Each selected correction must meet a selected startup inventory, since it must see a flag. Require that intersection and the equality of the new inventory with the flags on the union. Preserve disjointness of the selected old packets. The resulting product recovers the exact gas and all correction factors, with the old vacuum untouched. Terms in the exponent and corrections for the same box have the same square-free tag, so exponentiation and multiplication give exactly one plus the **sum** of those terms times the tag. No enlarged startup guard is required.

For the absolute price let $h$ be the total cardinality of old inventories in one such component. A site belongs to only a bounded number of whole boxes. Thus there are at most $C h$ selected corrections, even if several inventories meet the same correction. The old padded supports cost $O(h)$ covering balls, the new ones $O(h l^4)$, and the sum bounds the cover of the connected union. The original startup charge costs at least $c_5\beta\tau^2 h$ in the negative exponent. For a Hit sum through a prescribed site the inventories form a connected set in the graph of steps $O(q+B)$ within distance $O(q+B)$ of that site, in the sense that some first site lies within this distance. Indeed each inventory is internally connected at range $O(B)$, the old supports are padded by $O(B)$, and each selected box meets an inventory. Traversing a spanning tree costs at most $(1+q+B)^{C h}$ possibilities. The partition into old inventories can be encoded by a forest using steps $O(B)$, with the same bound by recording a parent or a root at each site. The choices of corrections and all fixed tag weights cost $\exp(O(h))$. The marked Hit sum at exponent 100 is therefore bounded by
$$
             \sum_{h\ge1}\exp\big(C h l^4-c_5\beta\tau^2 h\big)
                 \le b^{-K_0}
$$
for every fixed $K_0$ eventually, since $\beta\tau^2\asymp\exp(2v^2)$. This argument bounds sums of individual suprema. It also shows why a uniform global ratio bound suffices on exceptional data.

## 7. The original run

Use the linear rough cost at most $b^{1/8}$ and nonlinear cost $b^{o(1)}$ from the funded estimates, with all roots on a single time slice. In the notation of Wilson surface take
$$
                 D_i=A_i+b_i^{1/8+1/100}B_i'.
$$
Section 6 gives $D_N\le b_N^{-1/4}$ eventually. After the change of weights at each step and scalar extraction, the regular price is bounded by
$$
         C\ell^{\sigma'-2/5} A_{i+1}
                +b^{1/8+o(1)} B'_{i+1}
$$
for $\sigma<\sigma'<2/5$, and the rough plus gas price by $b^{o(1)}D_{i+1}^2+b^{-K_0}D_{i+1}$ for arbitrary fixed $K_0$. Here $b=b_{i+1}$ in the step bounds and $\ell\le\log b$. The scalar compensators in that proof cost less than every power times $D_{i+1}$ in the gas since the pre-centering price is polynomially small whenever $D_{i+1}\le b^{-1/5}$. Under this bootstrap the second regular term gains $b^{-1/100+o(1)}$ relative to $D_{i+1}$ and the weighted nonlinear term gains $b^{1/8+1/100-1/5+o(1)}$. This gives the contraction by $\ell^{-\eta}$ for each fixed $0<\eta<2/5-\sigma'$ on the deep tail, preserving the bootstrap. The anchor geometry is unchanged despite the size of the boxes.

Scalar deletion in [Wilson surface §6](Wilson-surface.md#6-terminal-estimate-and-deletion) now gives a zero-free single-copy expectation and an analytic quotient of the cell by that expectation and the original Schatten norm, within $O(a^{\sigma'})$ of $K^d/\|K^d\|_r$ on $|u|\le2$. The integral identities use the product of $1+uF_D^*$, so they apply to the cell of §4. Its real normalization is the normalization of that quotient. Cauchy's bound on $[0,1]$ followed by $|\partial \|V\|_r|\le\|\partial V\|_r$ proves (2). The same proof allows independent complex $u_D$ of modulus at most two. Thus the small length is for the actual simultaneous replacement.

The finite channels in (1) can carry correlations. A small normalized variation for deleting the last channels, or the strict bound in (3), is still missing. The calculation uses no assumption that a three-dimensional spin pressure is analytic.

## 8. Using the gauge freedom on the middle wall

There is an endpoint with the same conclusions and the sharper count
$$
             \log R\le C A\frac{(\log\log b)^4}{(\log b)^3}.       \tag{11}
$$
The improvement is possible because only $O(q)$ links per box require polynomial approximation on the entire group. Most middle wall links can be treated in a chart of width $b^{-1/2}\exp(3v^2)$ even though no global tree frame need be close to identity. We give the changes to §§4–6. The original homogeneous endpoint and the interpolation rule remain the same. The smaller $T_b$ of §4 remains the radius for evaluating the monomial prices of §6. The following larger cutoffs are used only in the approximating kernel.

**The common trees.** In each open two-dimensional face of the middle walls choose a tree on its strictly interior vertices, using edges between these vertices and depth $O(q)$. Make the same choice for all incident boxes. The trees have disjoint vertex sets. Call the remaining edges between vertices of the same open face its chords. Per box $O(q^2)$ links are chords and $O(q)$ links are outside both lists, the latter lying along the one-skeleton or incident to it. Apply (8) only to this last list. For each box, first put the face trees in tree gauge by rotations at their own vertices, with the identity rotation off their vertex sets. These rotations also apply to the half-boundary links incident to those vertices. The box inputs in this frame still transform under arbitrary original gauge changes by one common gauge at all vertices of each open face, the original gauge at its tree root, and the original gauges elsewhere. This follows by canceling along each tree. In particular the chord variables $W_e$ transform by conjugation. The convolution for a link outside the lists can equivalently be performed before fixing these trees, since no tree uses that link and (8) is bi-invariant.

**Cutoffs independent of the chord values.** Use a common indicator that all the $W_e$ in the box admit logs $w_e$ of norms at most $b^{-1/2}e^{3v^2}$, placing the indicator on both halves. To compute the other cutoffs, temporarily set the $W_e$ to identity in this face frame. Put this baseline list in the rooted box frame of §2 and impose on each half that all its gauged boundary link logs exist and have norms at most $b^{-1/2}e^{4v^2}$. These baseline tests use no chord variables in the face frame. Both kinds of tests respect the residual gauges, including when the two halves have different draws from (8).

On a healthy whole box, each chord is a loop of length $O(q)$ before filling and has chord distance from identity at most $P\tau$. All original gauged links have the same bound. Replacing the face chords by identities and applying retained noises changes each rooted walk by at most $P(\tau+b^{-10})$, so all tests pass. Conversely, when both kinds of tests pass, return the chord values and recompute the rooted box frames. The actual logs then have size at most $b^{-1/2}e^{5v^2}$ per link by telescoping along the paths. If the noises were retained, the unperturbed original tree-frame logs are in the $r_0$ polydisk as in §5. These estimates also hold for the rooted logs with **complex** chord logarithms of norms at most $2 b^{-1/2}e^{3v^2}$ on the passing baseline. Indeed the baseline links are unitary before the rooted gauge, and products of $O(q)$ matrices with perturbations of size $O(b^{-1/2}e^{3v^2})$ differ by at most $P b^{-1/2}e^{3v^2}$ by the product rule. The small logs are taken only after the rooted gauge.

**Polynomial half functions in the face frame.** Keep the construction of (7), changing the first vector bound and degree to $e^{6v^2}$ and $\lceil e^{20v^2}\rceil$. Increase $C_0$ as needed so the bound $e^{-c_2s/2}$ for each successive difference vector holds with a factor two to spare on the larger cutoff just given. In each half first compute the scalar $\exp(-\beta D_+)$ and vectors $z$ of §4 using the rooted log lists with the chords returned. Replace this scalar and each vector by their Taylor polynomials in all the $w_e$ through total degree $N_*=\lceil e^{30v^2}\rceil$. Use those polynomials in the half features of (7). Taylor coefficients here are taken with the other inputs in the face frame held fixed, on a passing baseline.

For the scalar and vectors the absolute errors are at most $\exp(-N_*/3)$ on the real cutoff. Indeed scale all chord logs by a common complex parameter of modulus two. By the preceding bounds and the polynomial norms in (5), the logarithm of the modulus of the scalar is bounded above by $P e^{10v^2}$ in absolute value, and the vectors have norm at most $P e^{5v^2}$. Apply the geometric tail of the one-variable Cauchy series. The scalar on the real slice is at least $\exp(-P e^{10v^2})$. Thus its Taylor polynomial stays positive and the approximated vectors still satisfy the norm bounds used for (7). To check the change of (7), the logarithmic derivative of $\sum_{k=0}^M w^k/k!$ is between zero and one for $w\ge0$. The two shifted arguments before and after approximation are nonnegative and differ by at most $P e^{6v^2}\exp(-N_*/3)$. Consequently the total relative change of the kernel on its passing set is at most $\exp(-N_*/5)$ eventually. Nonnegative Gram features are preserved. The simultaneous rescaling of the chord logs commutes with residual gauge changes, so the scalar polynomial is invariant and the vector polynomials have the same common adjoint covariance as before. These assertions concern the summed kernel in the original boundary data.

For (9) use the unchanged surrogate rule of §5, with noise only on the last list of links and with the adjusted first degree and norm bound. In particular the surrogate uses the original unapproximated $D_+$ and $z$. The additional polynomial error is smaller than $\exp(-l^{10})$ relative to the passing kernel. On healthy data all retained noises pass. The comparison in §5 on arbitrary data needs just the implication from passing a retained pair to the $r_0$ polydisk, the upper bound one for (7) before this last approximation, and the global tail bound, all of which hold here. There is no need to differentiate the face-frame tests in §6. The proof there and §7 are unchanged.

**Counting after the common gauge change.** In the fully assembled endpoint condition on the middle face tree links and rotate at their vertices in the full slab. All other links still have product Haar reference. This is one change of variables, since the trees agree on all common faces. A tree rotation used by any box affects that box only through the rotations it already used in the formula above. Indeed each vertex strictly inside a middle wall face belongs only to the two incident boxes. Hence the tree links become identities and their original Haar variables disappear. In the remaining variables each common chord occurs through its cutoff and a polynomial in its log coordinates. The baseline test is independent of it. The degree per chord in either half of any incident box is at most $N_*(1+\sum M)\le e^{60v^2}$ eventually. The common indicator can be absorbed into the reference measure on the chord, since its repetitions agree. Apply positive cubature to the resulting log coordinates for each such measure, to the sum of the degree bounds over all incident halves, a bounded multiple of the displayed bound. The logarithm of the number of nodes per chord is $O(v^2)$ in fixed dimension. The other common links cost $O(l)$ each by (8) as before. Convolutions in those links preserve the chord polynomial structure because their integration variables are independent of the chords.

The first vector's log feature count is $O(q^2 v^4)$. For each successive difference replace the crude bound of §4 by $(1+2m)^M$ on the number of monomials of total degree at most $M$ in $2m$ coordinates, using ordered lists padded by blanks. The sum of these log counts is $O(v\sum_{s<S}(1+(l/s)^3))=O(v(l^3+v))$. Thus
$$
       \log R\le C(A/q^3)(q^2v^2+ql+q^2v^4+v(l^3+v)),
$$
which proves (11). This improvement still leaves the finite-matrix estimate (3) open.

[Finite replay](checks/check_wilson_rank.py) checks rectangular relative spectra, wall forcing, quadrature and thermal comparisons. This proof uses the release at the pin of [Wilson surface](Wilson-surface.md#source-guide), in particular [the native cover](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Support.lean#L64), [the locality test](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Masks.lean#L84) and [the charge per flag](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/WILSON_STARTUP/Packets.lean#L82).
