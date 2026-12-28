# The short-distance Wilson defect and the four holonomies

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the proof, review and source tracing. We use [absolute descent on the funded run](Wilson-quotient.md#6-startup-induction-and-absolute-normalization). The holonomies left by a tree gauge give a definite positive term in the absolute log partition function. This term survives the two-cube subtraction. In particular **no sufficiently short physical scale can be the small reference box**, uniformly through mesh removal. The estimate at a larger physical scale remains open.

## 1. Common bulk and hypotheses

Fix the original history, its cutoff $N$, physical side and terminal level $j\le N$. Write $b=b_j$, $H=\log b$, $m=\exp((\log H)^2)$, $\tau=m/\sqrt b$, $\alpha=\beta_j\in[b/2,2b]$ for the actual represented coupling, and $d=\dim G$. Let $q_i$ be admissible periods for the descent, with $q=q_j$ satisfying
$$
                K_0 H^3\le q\le C_0 H^4.
$$
For any such terminal period $n=q$ or $2q$ with $n\le L/a_j$, use the fine period $n_N=n a_j/a_N$. Both fine Wilson partition functions use the same actual **bare** coefficient $\beta_{N,p}$. For constants uniform in the original cutoff and physical side, we prove
$$
          \log Z(C_{n_N})=n^4 w_j+\frac d2 H+O(\log H),              \tag{1}
$$
where $w_j$ is common to **all** these periods. In particular for $2q\le L/a_j$,
$$
    16\log Z(C_{q_N})-\log Z(C_{2q_N})=\frac{15d}{2}H+O(\log H).
$$
[Section 7](#7-all-short-periods-and-physical-times) removes the schedule restriction on the fine period, and bounds the thermal trace with only the first power of the double logarithm. The Lie algebra is compact simple. The holonomy volume argument in §5 applies to compact semisimple Lie algebras as well.

Here are the inputs. Write $a_*=\mathrm{clip.direct}$ and $l_*=\mathrm{clip.linear}$. On the funded run,
$$
           1/H\le l_*<a_*/16,\qquad a_*\le1.                 \tag{2}
$$
The actual funded receipt gives $10/l_*\le H$ by Funded.stoves.stage and Offstage.strain. The ratio satisfies $\ell_i\le \log b_i$ there as well. The remaining assertions in (2) are RG/PathActions, Clip.kink and the diagonal of PathData.metric_zero. By RG/History, Calendar.Fits.logCost for the preceding step, the path budget and reciprocal width are bounded by $\ell_{j-1}^{1/J(j)^2}\le H^{o(1)}$ since $J(j)\to\infty$. Thus every fixed absolute row moment satisfies
$$
        \sup_p\sum_k |r_{pk}|(1+\mathrm{length}_{pk})^h
              \le H^{o(1)}                                    \tag{3}
$$
by the exponential budgets for the row coefficients $r_{pk}$ in RG/PathActions. The loop budget is $\le 2m$. All estimates concern the deep tail, uniformly in the original cutoff and physical side.

There are $V=n^4$ sites. Write $F_j$ for the nonnegative density in [Wilson quotient (9)](Wilson-quotient.md#4-finite-changes-on-an-unfitted-period). Its reference uses the same path, clip, coupling, Haar convention and vacuum $v_j$ in every comparison. By (11) and §6 there,
$$
 \log Z(C_{n_N})=\log\int F_j+O(\exp(-c n/B_j)),\qquad B_j=\lceil H^2\rceil .
$$
Factor out $e^{v_j V}$. The regular sum and logarithm of the upper bound on the absolute gas are $o(1)$ in total. Indeed the absolute sum of masked regular terms is at most $V b^{-11/10}$ by the rooted bound evaluated at order zero. Dropping exclusion in the gas gives the bound $\exp(V(e^{-m^{1/5}}+b^{-12}))$ by the forced Hit bound and the gas correction in the descent. With no flags the gas equals one by compulsory nonempty inventories. The masked atoms in all channels cost at most
$$
      C V\big[bH^{o(1)}(\tau^3+\tau^4)+2m\tau^2\big]=o(1)
$$
by their admitted plaquettes, since transport is isometric. These bounds use RG/History, Conv and Calendar, RG/Activities, Valid, and RG/Masks, supBounds. Write $\mathcal G$ for the event that every plaquette chord is $\le\tau$. Off $\mathcal G$ the nonnegative base action in the identity channel alone charges at least $c\alpha l_*\tau^2$. Hence the contribution off $\mathcal G$ is at most
$$
                         \exp(-c m^2/H+o(1)),                   \tag{4}
$$
smaller than $\exp(-C V H)$ for every fixed $C$ eventually.

On $\mathcal G$ every signed channel is healthy and every row is kept. The remaining density is
$$
            \exp\{-\alpha\|\mathcal F(U)\|^2/2+o(1)\}.          \tag{5}
$$
Use the smooth, everywhere defined vector $\mathcal F$ consisting in each signed channel of $\sqrt{a_*}$ times all face matrix differences from identity in normalized Frobenius norm, and all transported curvature rows $\mathrm{ell}$, with the full vector divided by the square root of the number of channels. Its squared norm gives exactly the unclipped base sum times two. It vanishes at every flat connection. Its derivatives through order two in exponential link charts are polynomially bounded in $H$. In fact each product derivative inserts at most two bounded matrices, costing at most a constant times the square of the walk length for a second derivative, even for repeated visits, and (3) sums those costs. The same bound applies when the same parameter enters many links. In what follows $P$ may denote different fixed polynomials in $H$, independent of all holonomies.

## 2. Tree coordinates and almost commuting tuples

Use the box $[0,n-1]^4$ and take the spanning tree whose paths from the origin increase coordinates in a fixed order. Equivalently the parent edge decrements the last nonzero coordinate. Set the tree links to identity by root-fixed gauge. The masked terms and gas corrections are gauge invariant, and the covariant rows enter through their norms. The remaining positive links have product probability Haar for purposes of integration. This follows by first conditioning on the tree, since the gauge then acts by fixed left and right translations on each other link. Retain the four axis closing links $( (n-1)e_i,i )$ as variables $g_i$ with product Haar. Define $S(g)$ by putting $g_i$ on every positive link crossing the seam in direction $i$ and identity elsewhere.

On $\mathcal G$ every link is within $Cn^2\tau$ of $S(g)$ in matrix norm, and
$$
                      \max_{i,k}\|[g_i,g_k]-I\|\le Cn^2\tau,   \tag{6}
$$
where brackets denote the group commutator. Indeed a root path, one link and the reversed root path form a word of length $O(n)$ of displacement zero or $n e_i$ on the cover. Sorting by coordinate with adjacent swaps and cancelling reversals leaves the empty word or the axis circuit. Each swap costs at most one plaquette chord up to the fixed metric normalization, by unitarity. The same operation on a commutator of two axis circuits proves (6). Comparisons use periodically repeated links, including at crossings.

For any $g$ having a nonempty good fiber there is an exactly commuting tuple $u$ with
$$
                            |g-u|\le P\tau^\eta                 \tag{7}
$$
for a fixed $0<\eta\le1$. Apply the classical Łojasiewicz distance inequality on the compact real analytic manifold $G^4$ to the sum of squared matrix norms of the commutator errors. The closed matrix group is an analytic Lie subgroup. Finitely many local inequalities cover the zero set, with the complement of their union separated from zero. This gives uniform constants and a common positive exponent, also at tuples with larger centralizer. No parametrization of that set is used.

Write the remaining $3V-3$ free links as $\exp(y_e)S(g)_e$ in the physical color metric of Gauge/Colors. Denote insertion on those links by $F$, with all other entries zero, and let
$$
       L_u=D_{X=0}\mathcal F(\exp X\, S(u)),\qquad
       A_u=F^*L_u^*L_uF .
$$
The good fiber lies in $\|y\|_2\le P\tau$. Haar in these coordinates is $c_G^{3V-3}e^{o(1)}dy$, with $c_G$ the probability Haar density at zero, since the sum of chart errors is at most $P\tau$. Taylor expansion **only in the free links** gives, uniformly there,
$$
 \mathcal F(\exp(Fy) S(g))=\mathcal F(S(g))+L_uFy+O(P\tau^{1+\eta}).
                                                                    \tag{8}
$$
Indeed the difference of the linearizations costs $P|g-u|\|y\|$, by (3), and the quadratic remainder costs $P\|y\|^2$. The left side has norm at most $P\tau$ by health. Thus the exponent error from squaring is $O(bP\tau^{2+\eta})=o(1)$. Keeping the constant vector at the **actual** tuple in (8) avoids a loss from the possibly small exponent in (7).

## 3. A determinant with finitely many pins

Let $D$ be the flat covariant vertex gradient and $C$ the flat curl at $S(u)$, acting on left increments. Thus $D\phi(x,i)=\phi(x)-\operatorname{Ad}(S(u)_{x,i})\phi(x+e_i)$, and $C$ linearizes the face holonomies. Put $K=L_u^*L_u$. Flat gauge invariance and the direct term give
$$
                   KD=0,\qquad K\ge a_* C^* C.                 \tag{9}
$$
All signed channels give the same direct norm by permutation, inversion and conjugation. The differential of curvature is identity in color coordinates by Gauge/Curvature, leading_curvature.

Let $D_0$ denote $D$ on potentials zero at the root, with $G_0=D_0^*D_0$. Write $W$ for insertion on the four closing links alone. The square change of variables
$$
                       U=[D_0,F,W]
$$
has absolute determinant one. Its tree block on the nonroot vertices is triangular with diagonal blocks $\pm I$ in parent order, and its other diagonal block is a permutation. Both $U$ and $U^{-1}$ have polynomial norm, since one finds the potential by sums along paths in the tree. In particular $G_0\ge P^{-1}I$. Also
$$
               \|y\|\le P\|CFy\|,\qquad A_u\ge P^{-1}I.        \tag{10}
$$
For the first bound apply the word sorting argument of §2 to $\exp(tFy) S(u)$. Tree and closing links are fixed, every face is identity at $t=0$, and division by $|t|$ and passage to zero bound each free increment by $Cn^2$ times the largest linearized face norm. In particular $\|y\|_2\le C n^2\sqrt{3V-3}\|CFy\|_2$. The second follows from (2) and (9), with $A_u\ge c a_* n^{-8}I$.

Take $R$ to be the last block row of $U^{-1}$, so $R D_0=RF=0$, $R W=I$. Compare
$$
                 X=K+D_0D_0^*+R^*R,\qquad B=K+DD^* .
$$
The difference has rank at most $5d$. In the $U$ coordinates the gradient term is the squared norm of $G_0\phi+D_0^*(Fy+Wz)$, and the other two terms are $\|L_u(Fy+Wz)\|^2+\|z\|^2$. This proves $P^{-1}I\le X\le P I$ by successively bounding $z,y,\phi$ using (10) and the bound for $G_0$. Eliminating $\phi$ and then $y$ gives
$$
       \det X=(\det G_0)^2\det A_u\,
             \det\big(I+W^*L_u^*(I-\Pi)L_uW\big),              \tag{11}
$$
with $\Pi$ orthogonal projection onto $\operatorname{ran}(L_uF)$. The last factor has log between zero and $O(\log H)$ since its dimension is $4d$. This step keeps both powers of the rooted scalar determinant.

## 4. Twisted Fourier symbols and the common integral

Trivialize $S(u)$ on the cover by the frames $h(x)=\prod_i u_i^{\lfloor x_i/n\rfloor}$. They satisfy $h(x)S(u)_{x,i}=h(x+e_i)$. The transformed increments $\operatorname{Ad}(h(x))X(x,i)$ have twists $\operatorname{Ad}u_i$. On complexifying, their commuting unitary actions split into $d$ simultaneous eigenvectors with phase vectors $\theta$ represented in $[-\pi,\pi)^4$. Each has grid
$$
        k=(2\pi z+\theta)/n\pmod {2\pi},\qquad
        \lambda(k)=\sum_i|e^{\mathrm i k_i}-1|^2 .
$$
The eigenvalues of $D^*D$ are $\lambda(k)$. Write $D(k)$ for the column of $1-e^{\mathrm i k_i}$ and $C(k)$ for exterior multiplication by the opposite column on edges. Then $C(k)^*C(k)+D(k)D(k)^*=\lambda(k)I_4$.

For precision, form the $6\times6$ face matrix
$$
      M(k)_{pt}=\sum_{h:\,\mathrm{plaq}_{ph}=t}
                       r_{ph} e^{\mathrm i k\cdot\mathrm{offset}_{ph}} .
$$
In a signed channel $s$ let $J_s(k)$ act on the face components by the signed permutation of oriented faces with the phases for translating their lower corners. Specifically, the $ij$ row refers to the plane of $s e_i,s e_j$ in sorted positive order, with the exterior orientation sign and phase $e^{\mathrm i k\cdot v}$, where $v$ sums the negative vectors among $s e_i,s e_j$. The symbol of $B$ on every character is the same four-by-four matrix
$$
 \begin{split}
   B(k)&=C(k)^*T(k) C(k)+D(k)D(k)^*,\\
   T(k)&=a_* I_6+\operatorname{avg}_s
       J_s(k)^* M(s^t k)^* M(s^t k) J_s(k).                  \tag{12}
 \end{split}
$$
Indeed at a flat field the curvature vanishes, so no differentiated transport contributes to a linearized row. In the cover frame the undifferentiated transport is identity. A signed square has just the shift and sign described above, by Lattice/Path, travel_pull. A row offset is sent to its signed image. Even for winding walks we use the true cover offset, with its twist already included in the plane wave. In summing squared norms over starting sites one may use the cover lifts $s x$, since translating a lift by $n$ in any direction changes all summands at that anchor by the same isometry. This proves (12) by orthogonality, including for disconnected groups. Complexification counts both conjugate modes and gives the real determinant with no additional power.

It follows that
$$
   T(0)=I_6,\qquad a_*\lambda(k) I_4\le B(k)\le H^{o(1)}\lambda(k)I_4 .
                                                                    \tag{13}
$$
The first identity is metric_zero. All derivatives through any fixed order of $T$ are bounded by $H^{o(1)}$ by (3). For each character drop the **single** grid point $\theta/n$, the one with $z=0$. Every other point has torus distance $p=|k|\ge\pi/n$ from zero, so the remaining eigenvalues of both symbols lie in $[P^{-1},P]$, uniformly even if some angles are arbitrarily small. Denote sums with those points dropped by $\sum'$.

The root compression $G_0$ interlaces $D^*D$ with codimension $d$, and $X$ is a perturbation of $B$ of rank at most $5d$. Thus
$$
    \log\det A_u
       =\sum_{\theta}\sum_k'\big(\log\det B(k)-2\log\lambda(k)\big)
          +O(\log H).                                           \tag{14}
$$
Indeed choose a common polynomial interval $[P^{-1},P]$ containing the spectra of $X,G_0$ and all retained modes. Clip the scalar logarithm to its endpoint values outside this interval, including at zero. Eigenvalue counting functions differ by at most the rank or codimension. Summation of this monotone bounded function therefore costs $O(\log P)$ including the dimension difference. Deleting the finitely many exceptional terms costs the same, irrespective of their untruncated logarithms. Now use (11).

We give the grid error in detail because $a_*$ need not be bounded below by a constant. Put
$$
       f(k)=\log\det B(k)-2\log\lambda(k),\qquad
       I_j=\int_{\mathbb T^4} f(k)\,\frac{dk}{(2\pi)^4}.
$$
Uniformly for all the shifts,
$$
                        \sum_k' f(k)=V I_j+O(\log H).           \tag{15}
$$
To prove it, write $E(k)=B(k)/\lambda(k)$ for $p>0$. Then $f=2\log\lambda+\log\det E$. On $0<p\le 2H^{-1/4}$ we have $\|E-I\|\le p H^{o(1)}=o(1)$ by (12)–(13), and derivatives of positive orders $r\le8$ of $E-I$ cost at most $H^{o(1)}p^{1-r}$. Indeed $C/\sqrt\lambda$ has derivatives bounded by $C_r p^{-r}$ and $T-I$ vanishes at zero. A trace product for the order-$r$ derivative of $\log\det E$ with $l$ differentiated factors costs at most $C_r p^{-r}(pH^{o(1)})^l$. Thus $|f|\le C(1+|\log p|)$ there and $|\partial^r f|\le C_r p^{-r}$ for $1\le r\le8$. On $p\ge H^{-1/4}$ the derivatives of $E$ of order $r$ cost at most $H^{r/4+o(1)}$ and $\|E^{-1}\|\le H$ by (2). Differentiating the log determinant by traces gives $|\partial^r f|\le H^{5r/4+o(1)}$ and $|f|=O(\log H)$ there.

For any smooth periodic $g$, the error of the full shifted grid **sum** from $V$ times its normalized integral is at most
$$
                     C n^{-4}\sum_{i=1}^4\|\partial_i^8 g\|_1 .
$$
Indeed sum the Fourier coefficients at frequencies $n z$, $z\ne0$, with phases of modulus one, integrating eight times by parts along the largest component. The frequencies give a convergent $|z|^{-8}$ sum. Cut $f$ to zero for $p\le 3\pi/n$ and restore it smoothly by $p=4\pi/n$, using a scaled fixed cutoff. This deletes the omitted point, since $|\theta|\le2\pi$. The integral error times $V$ and the change on the other $O(1)$ grid points are $O(\log n)$ by the near-zero bounds and the retained lower bound $\pi/n$. The eighth derivative norms after cutting are at most
$$
              C n^4(1+\log n)+H^{10+o(1)} .
$$
Here the near-zero part off the transition costs $C\int_{3\pi/n}^{2H^{-1/4}}p^{-5}\,dp$, and the cutoff derivatives on the transition give the logarithm. Since $n\gtrsim H^3$ and $\log n=O(\log H)$ this proves (15). In particular $|I_j|=O(1+\log H)$. Equations (14)–(15) yield the uniform estimate
$$
                          \log\det A_u=d V I_j+O(\log H).       \tag{16}
$$

## 5. Volume of four almost commuting elements

**Lemma.** For a compact Lie group with semisimple Lie algebra of dimension $d$, let $g_1,\ldots,g_4$ be independent probability Haar. For $0<\epsilon<1/2$,
$$
 c\epsilon^{2d}\ \le\
 \Pr\left(\max_{i,j}\|[g_i,g_j]-I\|\le\epsilon\right)
 \ \le\ C\epsilon^{2d}(1+|\log\epsilon|)^d.                       \tag{17}
$$
Constants may depend on the group. The analogous estimate holds for ordinary volume of four Lie algebra elements in the unit ball with all Lie brackets of norm at most $\epsilon$.

We use a bi-invariant Riemannian distance on each component, with distinct components separated by a fixed sufficiently large distance, or the given faithful matrix norm. These distances are equivalent on a fixed compact group. The lower bounds in both settings follow by taking four balls of radius $c_1\sqrt\epsilon$ about the identity or zero. For the group use the local quadratic bound on commutators.

We give the upper bounds by induction on $d$, with the zero-dimensional case immediate. Here is the dimension observation used in both arguments. Let $\mathfrak h$ be the centralizer in $\mathfrak g$ of a Lie algebra element or the fixed algebra of a group element. Write $h=\dim\mathfrak h$ and $z=\dim Z(\mathfrak h)$. On $\mathfrak h^\perp$ the center acts by commuting skew maps. This action is faithful because a kernel vector would commute with all of $\mathfrak g$. Simultaneous diagonalization gives real two-planes with weights spanning a space of dimension $z$. Hence
$$
           d-h\ge 2z,\qquad 3(d-h)+2(h-z)\ge 2d.                 \tag{18}
$$

**Lie algebra.** First work on the annulus where the largest of the four norms is between $1/2$ and $1$, taking it to be the first. Near any possible value $X_*$ of that entry put $\mathfrak h=\ker\operatorname{ad}X_*$. Then $h<d$ by semisimplicity. Use coordinates
$$
           X_1=\operatorname{Ad}(\exp v)(X_*+u),\quad
                 u\in\mathfrak h,\quad v\in\mathfrak h^\perp .
$$
The derivative is invertible since $\operatorname{ad}X_*$ is invertible on $\mathfrak h^\perp$. Shrink to a chart with bounded density and conjugate the other entries by $\exp(-v)$. On $\mathfrak h^\perp$ the bracket by $X_*+u$ is still uniformly invertible and it preserves the splitting. Thus each of the other three perpendicular entries has norm $O(\epsilon)$. Their volume costs $O(\epsilon^{3(d-h)})$. The four parallel entries, including $X_*+u$, have brackets $O(\epsilon)$ by boundedness. Their projections on $[\mathfrak h,\mathfrak h]$ have the same property, while the central coordinates range over a bounded set. Apply the lower-dimensional estimate to that semisimple algebra of dimension $h-z$, rescaling the common bounded radius as needed. Finitely many charts suffice on the annulus. By (18) the bound there is $C\epsilon^{2d}(1+|\log\epsilon|)^{d-1}$.

Rescale the annulus by $r=2^{-k}$. Its volume factor is $r^{4d}$ and the bracket threshold becomes $\epsilon/r^2$. For $r^2>2\epsilon$ the powers of $r$ cancel, and the remaining ball has volume $O(\epsilon^{2d})$. The number of annuli costs one more logarithm. This proves the Lie algebra assertion.

**Group.** Suppose first that some entry, say the first, lies near $g_*$ with $\operatorname{Ad}g_*\ne I$. Put $H_*=C_G(g_*)$, $\mathfrak h=\operatorname{Lie}H_*$, so $h<d$. As above use local coordinates
$$
       g_1=e^v a e^{-v},\qquad a=g_*e^u,\qquad
             u\in\mathfrak h,\quad v\in\mathfrak h^\perp .
$$
The complement derivative is invertible by the definition of $\mathfrak h$. After conjugating the others by $e^{-v}$, each $g$ among them is in a fixed small tubular neighborhood of $H_*$ for all sufficiently small charts and thresholds. This follows by compactness since any limiting element commuting with $g_*$ belongs to $H_*$. In that tube write $g=e^w k$ uniquely with small $w\in\mathfrak h^\perp$ and $k\in H_*$. These are normal coordinates for the compact subgroup, with bounded densities and Lipschitz projection onto $w$ in a smaller tube. Since $a\in H_*$,
$$
               aga^{-1}=e^{\operatorname{Ad}(a)w}aka^{-1}.
$$
Thus $\|(\operatorname{Ad}(a)-I)w\|=O(\epsilon)$ and $|w|\le C\epsilon$ uniformly in this chart. The three normal integrations again cost $O(\epsilon^{3(d-h)})$. The four subgroup elements $a,k_2,k_3,k_4$ satisfy the commutator bound with $C\epsilon$ by smoothness. The $u$-density for $a$ is bounded relative to Haar on $H_*$. Project to $H_*/Z(H_*^0)^0$, a compact Lie group with semisimple Lie algebra of dimension $h-z$. The subgroup divided out is normal because it is characteristic in the identity component. Probability Haar pushes to probability Haar and projection is Lipschitz. Induction and (18) give the bound, including when the centralizer is disconnected.

The kernel of $\operatorname{Ad}$ is finite by semisimplicity. Outside small neighborhoods of this finite set in at least one coordinate the previous charts give a finite cover. Near a quadruple in the kernel, noncommuting base elements have a positive defect and can be omitted at sufficiently small threshold. For commuting base elements, remove them in the commutators since they centralize the identity component. Write the remaining elements as exponentials of small Lie elements $X_i$. Locally
$$
 \|[e^X,e^Y]-I\|\asymp\|(e^{\operatorname{ad}X}-I)Y\|
                    \asymp\|[X,Y]\| .
$$
For the first equivalence compare $e^{\operatorname{Ad}(e^X)Y}$ to $e^Y$ in a bi-Lipschitz chart. For the second use $\int_0^1 e^{t\operatorname{ad}X}\,dt$ uniformly close to the identity. Now use the Lie algebra bound already proved in this dimension. Adjust constants on any remaining compact range of thresholds. This completes the induction.

## 6. Integrating the holonomies and free links

On $\mathcal G$ restrict further to face chords at most $H^{12}/\sqrt b$. The omitted part costs at most $\exp(-c H^{23}+o(1))$ in the integral after factoring out the vacuum, by the direct quadratic term and (2). Together with (4) this is smaller than $\exp(-C V H)$ for every fixed $C$ eventually. On the retained part (6) now bounds the four commutators by $C H^{20}/\sqrt b$. By (17) the allowed tuples have measure at most
$$
                              b^{-d} H^{O(1)}.
$$
For fixed $g$ with a nonempty good fiber use (8), complete the square in $y$ and enlarge the integration to the full Euclidean space. The residual squared norm is nonnegative, so the conditional integral over that fiber in (5) is at most
$$
       e^{o(1)}\,[c_G(2\pi/\alpha)^{d/2}]^{3V-3}
                                 (\det A_u)^{-1/2}.             \tag{19}
$$
After (16) the bound is uniform, so no measurable choice of nearby commuting tuples is needed. Integrate it against the preceding volume bound.

For the reverse bound take all four $g_i$ within distance $b^{-1/4}H^{-A}$ of identity, with $A$ a sufficiently large fixed constant. This costs only $b^{-d}H^{-O(1)}$ in probability. The face products of $S(g)$ are identities or commutators, so every chord is $O(b^{-1/2}H^{-2A})$. By (3) this implies $\sqrt\alpha\|\mathcal F(S(g))\|=o(1)$ for large enough $A$. Keep $\|y\|_2\le c\tau$ with $c$ small. Every face chord increases by at most $C c\tau$ by telescoping the four links, so this set lies in $\mathcal G$. Use (8) with $u=1$ and with $\eta$ decreased to at most $1/2$, which is allowed since $|g-1|\le C\tau^{1/2}$. The exponent error is still $o(1)$. In integrating the affine Gaussian over this symmetric ball, pair $y,-y$ and use $\cosh x\ge1$ on the cross term. The constant term costs $o(1)$ in the exponent. For the centered Gaussian with precision $\alpha A_1$, the second moment of $\|y\|_2$ is at most $P/b$ by (10), so the ball has mass $1-o(1)$ since $m$ dominates every power of $H$. This gives (19) from below with $u=1$, times $1-o(1)$ on each such fiber. Positivity permits the restriction.

By (16) the lower bound is at least $\exp(-C V H)$ after the vacuum is removed, justifying the preceding tail omissions. Restore the scalar. We get
$$
 \log Z(C_{n_N})
    =v_j V+(3V-3)\log[c_G(2\pi/\alpha)^{d/2}]
        -\tfrac d2 V I_j-d\log b+O(\log H).
$$
The three missing link factors furnish $(3d/2)\log b+O(1)$, since $\alpha\asymp b$. This proves (1) with
$$
               w_j=v_j+3\log[c_G(2\pi/\alpha)^{d/2}]
                                  -\tfrac d2 I_j .
$$
All dependence on the path metric, cutoff and original history is allowed in this common coefficient. No estimate for $v_j$ is required.

## 7. All short periods and physical times

Write $a=a_N$, $R=at$ with integer $t\ge4$, and $h(u)=1+\log(1+\log\max(1,u))$. For $\Delta(t)=16\log Z(C_t)-\log Z(C_{2t})$ and $R\to0$ on the actual funded family,
$$
          \boxed{\displaystyle
          \Delta(t)=\frac{15d}{2}h(1/R)+O\big(1+\log h(1/R)\big).}  \tag{20}
$$
All constants here and below are independent of the actual physical period and finer cutoff. The two tori use the same original coefficient.

Take $j$ as in [Wilson quotient §7](Wilson-quotient.md#7-thermal-traces-and-state-counts) with $s=R$. First let $j\le N$. Both neighbors $\lfloor R/a_j\rfloor,\lceil R/a_j\rceil$ and their doubles fit within the large side at $j$ for all sufficiently small $R$, since $L\ge4$. They lie in the range of (1) with a fixed enlargement of $C_0$. Write $p=a_j/a$, an integer. For $k=t,2t$ bound $f(C_k)$ above and below by the pressures at the surrounding multiples $np$ just selected, by [monotonicity](Wilson-interfaces.md#2-a-closed-test-of-transmission). The common term is $p^{-4}w_j$ for both. The factors $(k/(np))^4$ on the remaining terms after multiplication by $k^4$ are $1+O(H^{-3})$. This proves (1) with leading bulk $(k/p)^4w_j$ for both $k$, with the same error. Since $b_j$ is affine with positive slope in $\log(1/R)+\log(R/a_j)$ and the last summand is $O(1+\log H)$, $H=h(1/R)+O(1)$. This proves (20).

If $j>N$, then $t<2K_0(\log b_N)^3$. Set $b=b_N$, $H=\log b$, $\alpha=\beta_{N,p}$, $n=t,2t$ and apply the same proof **directly to the Wilson action**. There are no extra terms, $v=0$, $a_*=1$, no rows, $B(k)=\lambda(k) I_4$ since the price is half the squared chord. Use chord threshold $\tau$ for $\mathcal G$, with the direct quadratic penalty everywhere. The only use of $n\gtrsim H^3$ in the terminal calculation was in (15). Here $f=2\log\lambda$, with $C_r p^{-r}$ derivative bounds on the entire punctured torus. The cutoff proof gives $O(1+\log n)$ for the shifted sum for every $n\ge4$, treating bounded $n$ directly after deleting the exceptional point. All other estimates use only $n\le C H^4$. Thus (1) again holds with the indicated Wilson bulk. Now $b_N$ is affine in $\log(1/R)+\log t$, with $\log t=O(1+\log H)$, as required.

**All transverse periods.** For any periodic rectangular box $B$ with all sides at least $u\ge4$,
$$
       0\le f(C_u)-f(B)\le 16[f(C_u)-f(C_{2u})].
$$
Keeping the other sides fixed, $f$ is convex in the reciprocal length by Hölder on the transfer eigenvalues. Increase any lengths below $2u$ to $2u$. Moving any remaining length $l\ge2u$ back to $2u$ retains at least half the nonnegative deficit by interpolation of reciprocals with $l=u$. Repeat in all four coordinates. Thus for a transverse box of $A$ sites with all sides at least $u$ and its own Perron-normalized transfer at this same coefficient,
$$
     \log\operatorname{Tr}T^u\le 2 A \Delta(u)/u^3 .
$$
Use the largest-weight bound and subtract the two rectangular pressures for lengths $u,2u$. On the actual spatial box use $u=\lfloor t\rfloor$ at sufficiently small $s=ta$ and use monotonicity from a fixed sufficiently small scale otherwise. For $0<t<4$ use the direct single-step and fractional-time estimates in Wilson quotient §7. This sharpens [the trace and count bounds](Wilson-quotient.md#1-the-estimates) to
$$
 \begin{split}
   \log\operatorname{Tr}T^t &\le C(L/s)^3 h(1/s),\qquad
                   s=\min(ta,1),\quad t>0,\\
   \log\#\{i:E_i\le E\} &\le C L^3+C(LE)^{3/4}h(E)^{1/4}.
 \end{split}                                                     \tag{21}
$$
Use $s_*=\min(1,(L^3/E)^{1/4}h(E)^{1/4})$ for the second inequality. The log-rank bound for [nonnegative cubature](Wilson-quotient.md#8-positive-channels-from-exact-cubature-on-a-spectral-subspace) likewise uses exponent $1/4$ on $h$. These estimates retain the infrared volume cost.

**Consequence for collars.** At $32\mid t$ with the parity and width requirements in [Wilson flow §1](Wilson-flow.md#1-a-one-sided-budget-of-two-thirds), (20) rules out its small total budget on all four rectangles when $R$ is sufficiently small. In fact at least one directional defect is $\ge\Delta(t)/15$, and its excited trace at period $t$ is at least $\exp(\Delta(t)/30)-1$. For the [signed integral](Wilson-collars.md#3-the-remaining-comparison-is-supported-on-shrinking-slabs) the reference contributes only a bounded quantity. The obstruction comes from the nearly flat winding data retained in (17)–(19), even after all extensive scalar terms have canceled. Nothing in this proof rules out a small defect at a larger bounded physical side.

## 8. Sources in the Wilson release

**Actual run and numerical bounds**

[`Independent/ConstructionRun:14`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L14) · [`R2I/Campaign/Accepted:60`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L60) · [`OPE/Therm/Request:12`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Therm/Request.lean#L12) · [`RG17/Feather:21`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG17/Feather.lean#L21) · [`Integration/NativePreselectedPostnumericPeriodRun:64`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Integration/NativePreselectedPostnumericPeriodRun.lean#L64) · [`RG/History:81`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L81) · [`RG/History:115`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L115) · [`RG/History:213`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L213)

**Density on the last torus and the linearization**

[`RG/Activities:98`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Activities.lean#L98) · [`RG/Activities:131`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Activities.lean#L131) · [`RG/Masks:164`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Masks.lean#L164) · [`RG/PathActions:45`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean#L45) · [`RG/PathActions:101`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean#L101) · [`RG/PathActions:139`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean#L139) · [`RG/PathActions:173`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean#L173) · [`RG/PathActions:210`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean#L210) · [`Gauge/MatrixGroup:115`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L115) · [`Gauge/Colors:91`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L91) · [`Gauge/Curvature:62`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Curvature.lean#L62) · [`Gauge/Curvature:78`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Curvature.lean#L78)
