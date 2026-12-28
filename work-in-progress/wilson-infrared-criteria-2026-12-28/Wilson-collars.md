# Four thin collars with a small absolute Wilson defect

**Jason Gray and Nick Etz**

OpenAI Codex assisted with proof development and review. This preliminary mixing estimate works at arbitrarily large inherited coupling in the bulk. The error in restoring the collars to that coupling remains open.

## 1. A nonabelian slab bound

Fix a compact **connected** matrix group with the Wilson weight and conventions of [the interface test](Wilson-interfaces.md#2-a-closed-test-of-transmission). Give its Lie algebra the normalized Hilbert–Schmidt metric $\|\xi\|^2=\operatorname{Tr}(\xi^*\xi)/N$ in the chosen representation. Let $D_G$ be the intrinsic diameter. Let the transverse geometry be a periodic cubic lattice with each side at least four, $A$ sites and $3A$ spatial links. Use integer times $0,\ldots,Jk$. The slab kernel $H(x,z)$ integrates the links between two fixed spatial configurations with probability Haar. Include the crossing plaquettes of all $Jk$ steps and all spatial plaquettes strictly between the end slices. Assign end slice weights outside.

**Theorem 1.** Take $k\ge1$ with $k\ge 140\beta D_G^2$. The following hypotheses suffice.

* All temporal plaquettes have arbitrary coefficients in $[0,\beta]$.
* At each spatial plaquette location in each of the $J$ consecutive cells of $k$ steps, the **sum** of spatial coefficients charged to that cell is at most $1/560$. Charge each interior spatial slice to the unique cell containing its time in the left-closed, right-open convention. Coefficients are nonnegative.

Put $\delta=6A\,2^{-J}$. If $\delta<1$ then uniformly in **all four** end configurations
$$
 1-\delta\le
 \frac{H(x,z)H(y,w)}{H(x,w)H(y,z)}
 \le(1-\delta)^{-1}.                                          \tag{1}
$$
There is no constraint on the complementary part of the torus.

**Temporal gauge.** Set the temporal links to identity by successive vertex rotations starting with identity on the bottom. The transformed top configuration is $z^g$ for a product Haar gauge $g$ at the top. This follows by conditioning on the temporal links, changing the integrated spatial links by Haar invariance, then averaging the column products of the independent temporal Haar reference variables. The action in these variables consists of independent chains of a spatial link through time, coupled by the spatial plaquettes. Prove (1) before the top gauge integral. On integrating the two sides, interchange the two independent upper gauges on the swapped side.

**One untouched chain.** Remove the Haar mean of every temporal plaquette as a common scalar. In a cell with no spatial interactions along a particular link, integrating the $k-1$ interior link variables gives a transition density $f$ of the product of $k$ independent central increments, evaluated at the relative endpoint. The [prefix flow](Wilson-thin.md#6-radial-escape-from-a-wilson-product) gives
$$
 \nabla^2\log f\ge -\beta/k,\qquad
 (\min f/\max f)^2\ge e^{-\beta D_G^2/k}.
$$
Indeed each increment moves on a geodesic of speed $1/k$ for a unit product direction. The absolute second derivative of $\mathrm{Re\,Tr}(e^{t\xi}U)/N$ is bounded by $\|\xi\|^2$ by the trace norm of $-\xi^2$. Sum over the increments and use the nonnegative variance in the log second derivative, then follow a minimizing geodesic from a maximizer. This gives explicit constants and allows different coefficients at every step.

**Two copies.** Work with fixed ends before gauge averaging, under either pairing. At one spatial plaquette location in one cell, let $W$ be the product of *all* its spatial factors in the two copies charged to that cell. Let $u$ be the sum of the corresponding coefficients in one copy. Expand
$$
 W=e^{-4u}+(W-e^{-4u}).
$$
Use a flag for the second summand. Given all fields these spatial flags are independent, with probabilities at most $1-e^{-4u}\le1/140$. Each flagged location joins the eight nodes consisting of the four spatial links at both coarse times of the cell. Every node represents a pair of replica variables. A segment touched by a flagged plaquette is kept in full, including its interior links. Its whole interior is assigned to that same component. This overconnects harmlessly when a factor lies exactly at the left endpoint.

On every untouched segment integrate the two chain interiors as above. Expand their paired density into the constant $(\min f)^2$ and a nonnegative remainder, joining its two nodes on the remainder flag. Conditional on spatial flags and the retained fields, these flags are independent with probabilities at most $1-e^{-\beta D_G^2/k}\le1/140$. Treat a requested chain flag on a touched segment as absent. For any prescribed list of distinct flags the probability that they all occur is at most $(1/140)^{\#\text{flags}}$. First bound the chain flags given the spatial flags, then bound the spatial flags given the original fields. There is no small conditional probability assertion after conditioning on a rare complete flag pattern.

**Crossing and switching.** Each coarse node meets at most two chain flags and eight spatial flags, since a spatial link belongs to four spatial plaquettes. Each flag has at most seven exits other than the entrance. A shortest crossing uses distinct flags and at least $J$ of them. From the $3A$ starting nodes the union bound gives
$$
 \Pr(\text{crossing})\le 3A\sum_{r\ge J}(70/140)^r=6A\,2^{-J}.
$$
Off crossing, exchange all components meeting the top, including isolated top nodes. Every nonconstant term is exchanged in its entirety or left unchanged. Closed terms are constants, the product Haar references are preserved, and the bottom is untouched. Thus the two unnormalized integrals have identical noncrossing mass, which is at least $1-\delta$ of either. This proves (1). The exchange uses integrated chain interiors in temporal gauge. It does not require exchanging fragments of a retained strong spatial plaquette in independent frames.

## 2. One reference for all four directions

Take the $n$-cube and set
$$
 k=\max(1,\lceil140\beta D_G^2\rceil),\qquad
 J=\lceil\log_2(48 n^3\,2^{16})\rceil,\qquad Jk<n .
$$
In each direction designate the slab of $Jk$ steps starting at zero. Let $\mathcal S$ be the **union** of all plaquettes spatial to a designated direction and strictly inside its slab. Give every plaquette in $\mathcal S$ the same coefficient $u_0=\min(\beta,1/(560k))$, counting overlaps once. Keep all others at the original $\beta$. On every intermediate rectangle and on $C_{2n}$ use the periodic lift of this **one** coefficient array. In particular plaquettes temporal for one direction may be weakened for a different direction, which Theorem 1 permits.

**Theorem 2.** For these modified absolute partition integrals,
$$
 |16\log\mathcal Z_0(C_n)-\log\mathcal Z_0(C_{2n})|
 \le 15[-\log(1-2^{-16})]<2^{-11}.                             \tag{2}
$$
In particular the reference exists at every fixed positive physical side on sufficiently fine meshes if $\beta=O(1+\log(1/a))$. The physical width of the changed region in any one direction is $O(a(1+\log(1/a))^2)$ there.

**Proof.** For an axis about to double, the untouched notation $H$ of Theorem 1 describes the chosen slab in that direction. Write $R(z,x)$ for the complementary kernel, including the two end slice weights. At transverse volume $A\le8n^3$ one has $\delta\le2^{-16}$. Integrate (1) against $R(z,x)R(w,y)$. The straight product gives the square of the original partition integral. The crossed product gives the doubled integral, since both halves have the same lifted coefficients. Thus the absolute directional log defect is at most $-\log(1-2^{-16})$. This calculation uses no time homogeneity or sign of the directional defect. Telescope the four log differences with weights $8,4,2,1$ to prove (2). The growth assertions follow for $n$ asymptotic to a fixed positive physical side divided by $a$.

## 3. The remaining comparison is supported on shrinking slabs

For a fixed actual regulator keep $\beta$ fixed, and raise only the coefficients of $\mathcal S$ and its periodic lifts from $u_0$ to $\beta$. Write $H_{\mathcal S}$ for the sum of the affected deficits on the relevant box. Then
$$
 \Delta(n)=\Delta_0(n)+
 \int_{u_0}^{\beta}\!
   \left[\mathbb E_{2n,u}H_{\mathcal S}
        -16\mathbb E_{n,u}H_{\mathcal S}\right]\,du .           \tag{3}
$$
This follows by differentiating the two finite positive integrals. The sign matters. Only an upper bound on this signed integral is needed. It can be written as sixteen times a sum over base plaquettes of differences between a lift and the base, by the exact translations through $n$ steps.

For each fixed connected group choose $4\le n\le R/a$ satisfying the displayed size condition, at all sufficiently fine meshes of each sufficiently large chosen volume, with compatible mesh subsequences allowed. A sufficient remaining estimate is that the integral in (3) is at most $2^{-11}$. This gives the [homogeneous box test](Wilson-interfaces.md#3-one-small-defect-suffices-in-four-dimensions) at the **original** coupling, and only then can one use its propagation and reconstruction. In the modified model no quadratic recurrence has been invoked. Connectedness enters the diameter estimate and no mixing between disconnected components is inferred.

**Why this is still difficult.** The changed fraction of plaquettes is $O(Jk/n)$, but their number is $O(n^3Jk)$. Treating a vanishing fraction as a small absolute free energy error would invalidate (3). Even a bounded physical correlation length for a handful of fixed smearings gives no such bound on these changing layers. A nontrivial common phase or a massless long wavelength mode could be destroyed by the weak slab. Theorem 2 gives no control of the price of that destruction. Unlike the [full cutoff comparison](Wilson-physical.md#1-a-matched-comparison-with-only-one-ultraviolet-error), both terms here use the same cutoff and no matched terminal couplings. One needs the response to restoring tangential interactions **inside** a thin slab, with the identical lift on the larger box.

## 4. A shrinking fraction can cost order one

The following test keeps the temporal kernel fixed within each comparison and changes only a positive spatial multiplier. It rules out filling the gap in (3) using just positivity, small changed fraction, a logarithmic bare coefficient and a mixed reference. It is an abstract three-state transfer, without the gauge and plaquette structure.

Let $\epsilon=n^{-2}$, $\beta=2\log n$, $D=\operatorname{diag}(1,1,\epsilon)$, and
$$
 C=\begin{pmatrix}1&\epsilon&1/2\\ \epsilon&1&1/2\\1/2&1/2&1\end{pmatrix},
 \qquad K=\sqrt D\,C\sqrt D .
$$
All entries are positive. On the antisymmetric line $C$ acts by $1-\epsilon$. On the symmetric plane its matrix in the normalized sum and third coordinate is
$\left(\begin{smallmatrix}1+\epsilon&1/\sqrt2\\1/\sqrt2&1\end{smallmatrix}\right)$, positive definite. In the corresponding block of $K$ the off-diagonal becomes $\sqrt{\epsilon/2}$ and the last diagonal becomes $\epsilon$. The two top eigenvalues of $K$ are $1+O(\epsilon)$ and $1-\epsilon$, and the last is $O(\epsilon)$. Thus the homogeneous directional defect tends to $\log2$.

Replace $D$ by identity on $w=\lceil(\log n)^2\rceil$ consecutive sites. The period product is cyclically $(DC)^{n-w}C^w$, and the doubled circle repeats this product. The positive matrix $C$ has a uniform Perron separation as $n\to\infty$, including in its limiting matrix, whose Perron vector is strictly positive. After division by the top eigenvalue to power $w$, $C^w$ satisfies (1) with an error tending to zero. Therefore the modified directional defect tends to zero by the same gluing proof. The restoration costs $\log2+o(1)$ although $w/n\to0$. The two high-weight states become degenerate in physical units at $a=1/n$. This is precisely the sort of memory the [thermal window test](Wilson-physical.md#4-test-the-energy-transferred-by-a-word) can ignore.

[Finite checks](checks/check_wilson_physical.py) exercise the example, the slab ratio with an asymmetric exterior on a finite group with the line contraction checked directly, and the signed restoration derivative.
