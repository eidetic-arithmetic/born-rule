# Convex position tests at three times for BFSS matrices

A cluster that has already separated can contain a continuum of smaller clusters moving inside it. Here we construct limits that compare the two descriptions without imposing any internal spectral or spatial decay condition. We use three observation times at a fixed ratio. The second difference of a convex function along a free trajectory has a sign. Near matrix collisions we use functions locally independent of the unresolved motions, so that the sign can be transferred from the center evolution.

## 1. Position tests

Use the [macroscopic propagation theorem](BFSS-Macroscopic-Propagation.md#1-localization-conventions), including its product version. Let $V$ be the Euclidean space of labeled commuting configurations, with trace metric and the relevant finite permutation group. It consists of the free nine-vectors and the lists of joint eigenvalues of each nonabelian tuple with their trace constraints. If entries in a list coincide at $x\in V$, denote by $P_x$ the orthogonal projection that averages within each group of equal entries. It leaves free vectors unchanged.

Call a smooth invariant function $f$ on $V$ **adapted** if for every $x$ it is locally a function of $P_x y$ for $y$ near $x$. In particular it is exactly independent of motions internal to the coincident groups there. We use bounded compactly supported such functions as probes. Write $f(X/T)$ also for a bounded invariant Lipschitz extension, supported in a fixed bounded set of the scaled positions. These extensions exist by [the comparison of commuting measurements](BFSS-Macroscopic-Propagation.md#5-scalar-observables-on-commuting-configurations) and an additional cutoff. Their differences are $O(T^{-1})$ in norm on a fixed energy band.

For one relative physical system fix a proper partition $\pi$ and a compact patch of separated slow centers with cross distances bounded below and center length bounded above. Take a slightly larger compact separated neighborhood and a tube about it. On the slow configuration space use an adapted probe $f$ supported in the inner patch with sufficiently small internal coordinates. The slow symmetry here includes permutations of equal blocks. We choose its extension supported in an inner tube as well. For $T>0$ define
$$
B_f(T)= f(b/T)P_T:\mathcal H_N\longrightarrow\mathcal H_\pi,
\tag{1}
$$
where $\mathcal H_\pi$ includes the entire internal Hilbert spaces and $P_T$ is the section projection of the macroscopic propagation theorem. Use a fixed larger cutoff in $X/T$, equal to one on the indicated support with a normal margin. Here $f$ is applied after projection in the slow variables. The choice of the larger cutoff has vanishing effect on bounded energy states, as follows also from the proof below.

### Theorem 1. Two-sided comparison on separated patches

For $\sigma=\pm1$ and $T_n=2^n$, the limits
$$
\begin{split}
\lim_{n\to\infty} e^{i\sigma T_n H_s} B_f(T_n) e^{-i\sigma T_n H_N},\\
\lim_{n\to\infty} e^{i\sigma T_n H_N} B_f(T_n)^* e^{-i\sigma T_n H_s}
\end{split}
\tag{2}
$$
exist strongly on the full respective spaces and are each other's adjoints. Here $H_s$ is the full slow Hamiltonian. The same result holds on any fixed constant multiple of these times. There is no restriction to the pure point part of an internal Hamiltonian.

The proof first gives a summable estimate on three-time differences within any one system. It then transfers this estimate to (1).

## 2. Convex functions that ignore unresolved motions

On a finite labeled space $V$, let $P_a$ run through the orthogonal projections grouping labels in each nonabelian list in every possible way. Include the identity, leave free vectors unchanged, and let $l(a)$ be the total number of groups. We need a smooth convex function $G$ of at most linear growth such that:

1. It is invariant and adapted.
2. Given finitely many real compactly supported adapted probes $f$, it can be chosen so that $G\pm c f$ are convex for a common $c>0$.

In the comparison between the physical system and a slow channel, one may take $G$ on the original single list, then restrict by inserting the labeled internal eigenvalues at their block centers. This insertion is an isometry from the slow labeled space onto the original labeled space, by the orthogonal weighted-mean decomposition. Probes on the slow list need only have the within-block and equal-block symmetries. We require their supports to be separated between the assigned blocks. Near a cross-block coincidence they vanish, so they are still adapted in the full list for the purpose of local constancy, even without the full permutation symmetry. The restriction of a fully adapted $G$ is adapted on the slow lists.

Here is a construction. Independently for each $a$ choose $s_a$ with a smooth probability density supported in $[\delta_l,2\delta_l]$, $l=l(a)$, identical laws at each level. Use small positive $\delta_l$, with $\delta_{l-1}/\delta_l$ larger than a sufficiently large fixed constant depending on the number of labels. Set
$$
G(y)=\mathbb E\max_a e^{s_a}(1+|P_a y|^2)^{1/2}.
\tag{3}
$$
This is smooth: in the logarithms of the positive square roots it is the convolution of the maximum of finitely many exponentials with a smooth compactly supported density. It is convex and invariant. An active term satisfies
$$
|(1-P_a)y|^2\le C\delta_l(1+|y|^2)
\tag{4}
$$
by comparison with the identity term. If two equal labels of $y$ in the same list were in different groups, merging those groups would cost at most $C_N\delta_l(1+|y|^2)$ in the projected squared length. This follows since each of the two group means is within $|(1-P_a)y|$ of the common label. The gain from increasing $s_a$ to at least $\delta_{l-1}$ outweighs the loss by the choice of ratios. Therefore every active projection groups those labels together. The same holds in a neighborhood of that point by compactness of all parameter intervals and strict exclusion of the offending projections. This proves adaptation.

On a compact region of interest choose all $\delta_l$ small enough that every active group lies inside one of the groups on which each probe is locally constant under redistributing its labels at fixed mean. More precisely cover the region by finitely many neighborhoods of points $x$ where the probes factor through $P_x$, and where different groups at $x$ within each list remain a positive distance apart. By (4), any active grouping in that neighborhood refines the grouping at $x$, taking the minimum of the finitely many gap margins. Consequently $f$ factors locally through each possibly active $P_a$. The Hessian of $(1+|P_a y|^2)^{1/2}$ is bounded below by $(1+|P_a y|^2)^{-3/2}P_a$, so the Hessians of the active functions dominate $\pm c f''$ for sufficiently small $c$ on this region. Shrinking neighborhoods as needed, the maximum after adding $\pm c f$ is locally convex, hence globally convex. Outside the compact region containing the supports use convexity of (3). This proves both properties. The same construction applied to a single internal system and composed with a smooth scalar cutoff gives invariant adapted functions equal to one near zero with support in any prescribed ball, since (3) is between $\sqrt{1+|y|^2}$ and $e^{2\max\delta_l}\sqrt{1+|y|^2}$.

## 3. Three times and the free sign

Take $q>1$ close to one, with the precise smallness fixed after choosing finitely many patches. For a bounded position test $g$ on one system set $U(h)=e^{-ihH}$ and
$$
D_T(g)=\frac{q\,U(h_+)^*g(X/(qT))U(h_+)
 -(q+1)g(X/T)+U(h_-)^*g(X/(T/q))U(h_-)}{q-1},
\quad h_\pm=\sigma(q^{\pm1}-1)T .
\tag{5}
$$
All constants below may depend on this fixed $q$. In a free center system use $x=c/T$ and center momentum $p$. Its classical expression is
$$
\frac{q\,g(x_+)-(q+1)g(x)+g(x_-)}{q-1},
\qquad x_\pm=\frac{x+\sigma(q^{\pm1}-1)p}{q^{\pm1}} .
\tag{6}
$$
Since $q x_++x_-=(q+1)x$, (6) is nonnegative for convex $g$.

We give the quantum version used below. On a bounded set of scaled positions, suppose $g$ agrees with a convex function on a neighborhood containing every $x,x_\pm$ in use at bounded momentum. It can be extended smoothly with compact support outside this neighborhood. Let $v$ be supported in that scaled set, with momenta outside the indicated bound of norm at most $C T^{-1}M$ and $\|v\|\le M$. Allow fixed margins in both positions and momenta. Then
$$
\langle v,D_T^{\rm free}(g)v\rangle\ge -C T^{-1/2} M^2 .
\tag{7}
$$
Additional internal variables are spectators. To see this, use normalized coherent vectors
$$
(\pi_{\rm circ} T)^{-m/4}
    \exp(-|c-Tx|^2/(2T)+i p\cdot(c-Tx)),\quad m=\dim c,
$$
with measure $(T/(2\pi_{\rm circ}))^m dx\,dp$ and $\pi_{\rm circ}$ the circle constant. Their squared overlaps with $v$, taking the spectator norm, integrate to $\|v\|^2$ by Fourier inversion. At time $h$ the free center evolution sends a vector to a Gaussian centered at $Tx+hp$, of position width $O(\sqrt T)$ for $|h|\le C T$. Its momentum width is $O(T^{-1/2})$. Integrating the overlaps against the corresponding classical value of $g$ gives the quantum pairing up to $C T^{-1/2}\|v\|^2$: relabel the propagated centers by $Tx+hp$, integrate first in momentum and use the Gaussian convolution of the multiplication function with this width. The mass outside enlarged position and momentum supports is $O(T^{-2})M^2$ by the same marginal identities and Gaussian tails. Integrate the sign of (6) on the remaining phase region to obtain (7). With no center directions the difference of a constant is zero.

We also use that the free operators in (5) commute up to $O(T^{-1})$ in norm with any bounded multiplier $a(c,Y)$ with $\|\nabla_c a\|_\infty\le C/T$, where $Y$ is a spectator. Indeed by Fourier expansion of a smooth compact center $g$, its evolved exponentials act by a phase and a translation by at most $C|\xi|$ for Fourier variable $\xi$, since $|h|/T$ is bounded. The integral of $|\xi||\widehat g(\xi)|$ is finite.

## 4. Localization of the three-time estimate

Fix an energy band $\mathbf1_{[0,K]}(H)$ and a convex $G$ as in Section 2. Take a large $B$ beyond all the probe supports and beyond ten times the speed in [the spectral cutoff estimate](BFSS-Macroscopic-Propagation.md#2-speed-and-spectral-cutoffs) for a smooth cutoff equal to one on this band with margin. We may enlarge $B$ for any of the finitely many larger energy bands used below. Cut $G$ to zero outside $|x|\le 5B$, leaving it unchanged through $4B$, with smooth radial cutoff. This is only an outer truncation. It need not itself be adapted in the transition region. Denote the resulting bounded invariant extension by $G_B$ with support in $|X|\le 6B$. Use the indicated real linear combinations of extensions when considering $G_B\pm c f$.

For $g=G_B$ or $G_B\pm c f$ as in Section 2 we claim on the energy band
$$
\langle u,D_T(g)u\rangle\ge
  -C\left(T^{-1/2}\|u\|^2+
          \|\mathbf1_{\{BT\le |X|\le 10BT\}}u\|^2\right).
\tag{8}
$$
In a fixed compact inner region the same bound, without the second term, holds for $a(X/T)u$ with any fixed smooth invariant cutoff $a$ supported well inside $|x|<B$. Moreover
$$
\langle a u,D_T(G_B)a u\rangle\ \le\
 C\left(\langle u,D_T(G_B)u\rangle
        +C'\big(T^{-1/2}\|u\|^2+
              \|\mathbf1_{\{BT\le |X|\le10BT\}}u\|^2\big)\right)
\tag{9}
$$
with the scaled argument of $a$ understood. We prove (8)–(9) before summing.

**Choice of patches.** On the compact commuting locus in $|X|/T\le 2B$ choose a finite covering by scaled patches with nested margins. Around any point use the distinct center groups of that point, allowing a factor with no splitting. By adaptation all untruncated tests depend there only on the grouped centers. On a smaller patch and its chosen enlargements this holds also at the nearby rescaled arguments $X/(qT),X/(T/q)$ if $q$ is sufficiently close to one. At each splitting point the center distances are bounded below on the rescaled patch, so the [local propagation theorem](BFSS-Macroscopic-Propagation.md#1-localization-conventions) applies. If no splitting occurs use only the original free coordinates as centers and the identity comparison. Take the margins first. Then choose $q$ close enough to one that all three times obey that theorem and all classical center translations and rescalings in (6) at the energy-bounded momenta (with fixed margin) stay in the corresponding larger center patches. This is possible because there are finitely many fixed compact patches. In the center variables the required functions can be taken to be the restrictions of the untruncated functions to the grouped linear subspace near this patch, extended smoothly with compact support. In particular the sign of (6) holds there by the global convexity on the labeled space.

Supplement these patches by a compact region separated from commuting tuples, a transition region with closure in $B<|X|/T<10B$, and an exterior beyond $7B$. Take a smooth invariant partition in squares $\sum_l \chi_l^2=1$ in the scaled variables subordinate to these sets, with fixed enlarged supports. It can be constructed by averaging subordinate cutoffs over the compact groups and normalizing in squares. The commuting patches can use smaller inner sets than the ones where the test depends only on the centers. Take $q$ closer to one if necessary for propagation through all the margins.

**Localizing both inputs.** Insert $\sum_l\chi_l^2$ on the first side of the quadratic form. For each $l$ the second input may be replaced by $a_l u$ where $a_l$ equals one on an enlargement of $\operatorname{supp}\chi_l$ and has support in the next enlargement. The error is $O(T^{-1})\|u\|^2$. Indeed after multiplication, each input can be projected by a larger smooth spectral cutoff with that norm error by [the cutoff commutator bound](BFSS-Macroscopic-Propagation.md#2-speed-and-spectral-cutoffs). Evolution through $h_\pm$ then leaves initially separated supports disjoint up to tails smaller than any inverse power by that same speed estimate. All the time measurements are multiplication operators. This argument applies also to nested position cutoffs on $u$.

The noncommuting compact region costs $O(T^{-2})\|u\|^2$ by the norm tail in the [fourth-power estimate](BFSS-Uniform-Projection.md#theorem-2-fourth-power-bound). The exterior contribution vanishes up to $O(T^{-1})\|u\|^2$ since the tests vanish there with margin. On the transition pieces the two localized inputs bound the pairing by $C\|\mathbf1_{\{BT\le |X|\le10BT\}}u\|^2$, up to the same errors. This step avoids having to keep the convex function bounded on the entire space.

On a commuting patch put $v=P_T a_l u$, with the local comparison map. The pairing with inputs $\chi_l^2 u,a_l u$ is, up to $C T^{-1/2}\|u\|^2$,
$$
\langle \widetilde\chi_l^2 v, D_T^{\rm free}(g_c)v\rangle ,
\tag{10}
$$
where $g_c$ is the smooth restricted center test just described and $\widetilde\chi_l$ is the original cutoff evaluated at $b$ with normal coordinate zero, in scaled variables. To check (10) apply both lines of (1) and [the scalar measurement rule](BFSS-Macroscopic-Propagation.md#5-scalar-observables-on-commuting-configurations) at the three times. The internal evolution cancels in the slow pairing because $g_c$ depends only on centers. The initial cutoff can be evaluated at $z=0$ after projection: by duality the difference costs at most $C T^{-1}\||z|L\|=O(T^{-3/2})$ in the fiber. The cutoff in $P_T$ can be chosen one with margin on all these initial supports. If $g_c$ is taken with an extra extension outside the center patch, the slow spectral cutoff and the propagation margin make the replacement harmless at the two other times as well. There is no choice of a finer partition made after evolution.

The multiplier $\widetilde\chi_l$ has bounded center derivative $O(T^{-1})$. Commute one copy across the free expression by the last estimate of Section 3. Thus (10) equals
$$
\langle P_T\chi_l u,D_T^{\rm free}(g_c)P_T\chi_l u\rangle
       + O(T^{-1/2})\|u\|^2.
$$
The input has center support within the chosen patch and momenta bounded up to norm error $O(T^{-1})\|u\|$ by the slow spectral cutoff. Apply (7) to conclude (8). This localization first on one side, then through the free multiplier, is important because a raw commutator with an evolution for time comparable to $T$ need not be small.

For an additional smooth position cutoff inside $B$, the argument applies as written to the cut input, by the cutoff version of the propagation theorem. For (9), first rescale the real cutoff $a$ by a constant to have $|a|\le1/2$. Use $a$ and $(1-a^2)^{1/2}$ on the two sides in the same localization argument. On every inner patch the two extra factors commute across the free comparison up to $O(T^{-1})$, and their squares at $z=0$ add to one. Outside these patches $a$ is zero or the noncommuting error applies. Thus the sum of the two cut quadratic forms equals the original one up to $O(T^{-1/2})\|u\|^2$. Apply (8) to the complementary cutoff and undo the constant. This proves (9). A finite collection of cutoffs and probes can be accommodated at once.

## 5. Summation in a single system

Let $T_n=T_0q^n$, $T_0\ge1$, $u_n=e^{-i\sigma T_n H}u_0$, with $u_0$ in the fixed band. Write
$$
e_T(u)= T^{-1/2}\|u\|^2+
          \|\mathbf1_{\{BT\le |X|\le10BT\}}u\|^2 .
$$
Then $\sum_n e_{T_n}(u_n)\le C\|u_0\|^2$. Indeed the spatial term at $T_n$ can be bounded in norm by the initial norm on $BT_n/2\le |X|\le 11BT_n$ plus $C_m T_n^{-m}\|u_0\|$. Insert a smooth energy cutoff and use the speed estimate on the other initial positions for time $T_n$. These initial annuli have bounded overlap at the fixed ratio $q$.

Put $g_n=\langle u_n,G_B(X/T_n)u_n\rangle$. The three-time form is the difference of consecutive slopes,
$$
\langle u_n,D_{T_n}(G_B)u_n\rangle
 =\frac{qg_{n+1}-g_n}{q-1}-\frac{qg_n-g_{n-1}}{q-1}.
\tag{11}
$$
Partial sums are uniformly bounded by $C\|u_0\|^2$. By (8) we may choose $C_0$ so that
$$
\mathcal E_T(u)=\langle u,D_T(G_B)u\rangle+C_0 e_T(u)\ge0,\qquad
\sum_{n\ge1}\mathcal E_{T_n}(u_n)\le C\|u_0\|^2 .
\tag{12}
$$
The coefficient can be increased a fixed number of times. In particular (9) gives a summable upper bound for the localized convex differences, with the $T^{-1/2}$ errors included.

For any real adapted $f$ dominated as in Section 2 use (8) on $G_B\pm c f$ to obtain on this spectral band
$$
|\langle v,D_T(f)u\rangle|
       \le C \mathcal E_T(v)^{1/2}\mathcal E_T(u)^{1/2}.
\tag{13}
$$
Indeed the two inequalities bound a self-adjoint form above and below by a positive form, and polarization after rescaling the two arguments gives (13). Real and imaginary parts give the complex case. The bound uses **the same** positive form for the two arguments on that system.

## 6. Transferring the differences between systems

Fix bounded spectral bands on the physical and slow sides, leaving room for a larger smooth band on the slow side. Choose $G$ on the single labeled physical space as in Section 2 so its restriction to the slow lists dominates the probe $f$ in (1). Use the same $B$ on both sides, large enough for all these bands and for the entire support of (1) and the auxiliary cutoffs. The restriction of $G_B$ to the slow commuting lists uses exactly the same radial cutoff by the isometry of insertion. Choose $q=2^{1/m}$ with $m$ a sufficiently large integer for all margins in the two systems. We will use (12) both on the physical band and on the enlarged slow band.

Put $u_n=e^{-i\sigma T_n H_N}u_0$, $w_n=e^{-i\sigma T_n H_s}w_0$ and
$$
b_n=\langle w_n,B_f(T_n)u_n\rangle,\qquad
\Delta b_n=\frac{q b_{n+1}-(q+1)b_n+b_{n-1}}{q-1}.
$$
We claim, with $T=T_n$,
$$
\Delta b_n
 =\langle w_n,D_T^{\,s}(f)v_n\rangle
     +O(T^{-1/2})\|w_0\|\|u_0\|,
\quad
v_n=\kappa_s(Q_s)P_T a(X/T)u_n ,
\tag{14}
$$
where $D_T^{\,s}$ denotes (5) in the full slow system. Here $a$ is a fixed smooth physical cutoff and $\kappa_s$ a fixed enlarged spectral cutoff. We make their choice precise.

Use the compact slow support of $f$ and its insertion into the tube with zero normal displacement. Choose successively larger compact neighborhoods of that set inside the tube, leaving positive margins to the boundaries. At $T$ and the two adjacent times, $P_T$ and $P_{q^{\pm1}T}$ use the **same section** at a fixed $b$, since the fast operator is in physical coordinates. They can use the same cutoff equal to one on all the inner neighborhoods, in the sense that their cutoffs are all identically one there. If the support of the slow probe is prescribed only on commuting lists, choose a bounded Lipschitz slow extension supported inside the indicated slow patch. Outside a small fixed normal neighborhood of the inserted support the projection followed by this slow multiplier has norm $O_m(T^{-m})$ for the finite powers needed, by normal oscillator moments. Thus after the probe each comparison cutoff may be replaced by the one at scale $T$, with that small error.

Take $a$ equal to one on an enlargement of these inner neighborhoods, with support in a still larger one where the comparison cutoff equals one with margin. When the physical packet in (14) is evolved through either $h_\pm$, the omitted $(1-a)u_n$ can contribute to (1) only at cost $O(T^{-1})\|u_0\|$. This follows by inserting a larger smooth energy cutoff after the position cutoff and using finite speed with the fixed margins and small $q-1$, as in Section 4. Apply [the macroscopic comparison (1)](BFSS-Macroscopic-Propagation.md#1-localization-conventions) to the remaining $a u_n$ over these same intervals. We can take $\kappa_s$ equal to one on a sufficiently large band to lose only $O(T^{-1})\|u_0\|$ in the initial transfer by [(4) of that theorem](BFSS-Macroscopic-Propagation.md#3-the-small-paired-charge-error) and the position cutoff estimate. This proves (14) at the common time $T$ for all three terms. The choices can include a finite union of the specified slow patches by using the one uniform tube and making $q-1$ small after fixing the margins.

The key further assertion is
$$
\sum_{n\ge1}\mathcal E_{T_n}^{\,s}(v_n)\le C\|u_0\|^2 ,
\tag{15}
$$
although the transferred vectors need not themselves form a slow orbit. Indeed the support of $P_T a u_n$ is in the inner bounded region away from the exterior velocity cutoff, and the spectral replacement costs $O(T^{-1})$. Thus the shell error in (12) is summable. At each of the three times, by the local evolution comparison, norm recovery and [compatibility of the full and slow scalar measurements](BFSS-Macroscopic-Propagation.md#5-scalar-observables-on-commuting-configurations),
$$
\langle v_n,D_T^{\,s}(G_B)v_n\rangle
 =\langle a u_n,D_T(G_B)a u_n\rangle
      + O(T^{-1/2})\|u_0\|^2 .
\tag{16}
$$
The slower internal coordinates need not be collapsed when making this comparison. On the commuting part of the patch the original-list $G_B$ is exactly the slow $G_B$ evaluated after the labeled insertion. This is why the convex functions were chosen together. Apply (9) and (12) on the physical side to prove (15).

By (13)–(15),
$$
|\Delta b_n|\le C\sqrt{\mathcal E_{T_n}^{\,s}(w_n)}
                       \sqrt{\mathcal E_{T_n}^{\,s}(v_n)}
                  +C T_n^{-1/2}\|w_0\|\|u_0\|.
\tag{17}
$$
The sum of absolute values on any tail therefore tends to zero for fixed $u_0$ uniformly on the unit ball of $w_0$ in its energy band, by (15) and the Cauchy–Schwarz inequality. It also tends to zero for fixed $w_0$ uniformly on the physical unit ball in its band by (12). In each direction it is the fixed argument that provides the vanishing tail.

## 7. Strong limits

Write $B_n$ for the operator in the first line of (2) evaluated on the geometric sequence $T_n=T_0q^n$, compressed on the two fixed energy bands. Estimate (17) proves that
$$
L_n=\frac{qB_{n+1}-B_n}{q-1}
$$
is strongly Cauchy, and so are its adjoints. Since $B_{n+1}=q^{-1}B_n+(1-q^{-1})L_n$, the $B_n$ and their adjoints converge strongly to the corresponding limits. For instance iterate the formula and split the geometric sum at a fixed large index. These conclusions hold on the subsequence $T_0 2^j$, independently of the sufficiently fine ratio chosen for the bands.

Finally no output norm is lost on removing the energy compressions. For fixed input band, $P_T$ and $P_T^*$ take that band into a sufficiently large fixed band on the other side up to a norm tending to zero. For $P_T$ this was (4) of the propagation theorem. For $P_T^*$ use the forward estimate (6) of that paper and a cutoff commutator of size $O(T^{-1})$ to get
$$
\|(Q P_T^*-P_T^*Q_s)w\|\le C T^{-1}\|w\|_{Q_s}
$$
on the slow graph, followed by the same Fourier Duhamel argument. Multiplying by the bounded Lipschitz slow probe preserves this property since its commutator with $Q_s$ is $O(T^{-1})$. Thus band-limited inputs have strong limits without the output cutoffs, and uniform boundedness and density give the full assertion. This proves Theorem 1. $\square$
