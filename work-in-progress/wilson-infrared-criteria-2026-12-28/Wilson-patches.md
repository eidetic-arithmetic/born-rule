# Local Wilson replica patches approach the minimum odd length

**Jason Gray and Nick Etz**

OpenAI Codex assisted with proof development and independent review. We treat the [original four-family vertical-link experiment](Wilson-swap.md#3-an-explicit-local-positive-path), including sharing among all incident edges of each type. Every finite cubic torus with three or more nonempty patches has [strict excess](Wilson-overlap.md#2-exact-classification-on-finite-graphs). We prove a uniform upper bound tending to zero for that excess on patches of shrinking physical diameter. This leaves the magnitude of the endpoint as an open infrared question.

## 1. The estimate and the remaining measurable number

Use the four transverse rectangles of [Wilson flow](Wilson-flow.md#1-a-one-sided-budget-of-two-thirds), $n=32d$, $d$ even, transverse sides $n$ or $2n$. First work with period **$2d$** in the transfer direction. The same proof works with period $n$ using $n/2$ in place of $d$. Let $b=\dim G>0$, $\beta\to\infty$ with $\beta=O(1+\log n)$, and use a faithful unitary Wilson representation. Partition the spatial links by the origins of the positive edges into [the boxes of Wilson flags §5](Wilson-flags.md#5-mesoscopic-blocks-and-a-single-opposite-pair) of sides between $B$ and $2B$, where
$$
 B=\left\lceil\sqrt{\frac{20000\log n}{b\log\beta}}\right\rceil .
$$
On each box independently choose all straight with prior $1-t$ or all crossed with prior $t$. The two opposite cuts have separate choices. In the joint law weight the choices by the field integral. In particular this law need not make the choices independent.

Write $K$ for the unnormalized Wilson transfer, $T=K\otimes K$, $J$ for full replica swap and $M_S$ for the doubled step crossing exactly the link set $S$. Let $m$ be the number of boxes and $k(S)$ the number crossed in a union $S$ of boxes. Use
$$
 W_S=T^{(d-1)/2}M_S T^{(d-1)/2},\qquad
 w(t)=\frac{\sum_S (1-t)^{m-k(S)}t^{k(S)} W_S}
            {\|\sum_S (1-t)^{m-k(S)}t^{k(S)} W_S\|_{\rm HS}},
 \qquad Qw=(w-wJ)/2 .
$$
Positive spectral calculus is used only for the sandwich. In scalar products the two half powers give integer steps. Put
$$
 p=2\log\operatorname{Tr}K^{2d}-\log\operatorname{Tr}K^{4d}.
$$

**Theorem.** The following estimates hold without prior bounds on the spectrum.
$$
 0\le \int_0^{1/2}\|Qw'(t)\|_{\rm HS}\,dt-\sqrt{(1-e^{-p})/2}
       \le O_G(n^{-100}).                                      \tag{1}
$$
At $t=1/2$ let $\sigma,\tau$ be signs, straight positive and crossed negative, of any one box on each of the two opposite cuts. They have mean zero and
$$
 \mathbb E(\sigma\tau)=\tanh(p/2)+O_G(n^{-100}).                \tag{2}
$$
Thus on the shorter tori, a bound $\mathbb E(\sigma\tau)\le1/4$ in the mesh limsup on each rectangle suffices for the original small-defect theorem at one admissible scale. We do not prove this last bound.

## 2. Gaussian midpoints keep the four independent gauge families

Use the real vector space of complex matrices with normalized Hilbert–Schmidt norm, real dimension $D$ and its metric Lebesgue measure. Set
$$
 k(Y,x)=(2\beta/\pi)^{D/4}e^{-\beta\|Y-x\|^2}.
$$
For $x,z\in G$,
$$
 \int k(Y,x)k(Y,z)\,dY=e^{-\beta\|x-z\|^2/2}
                         = e^{-\beta h(xz^{-1})}.
$$
Write $x^g_e=g_v x_e g_w^{-1}$ for $e=(v,w)$. Let $R(Y,x)$ be the spatial half weight at $x$ times the Haar average over one vertex gauge $g$ of $\prod_e k(Y_e,x_e^g)$. Then $K=R^*R$ by invariance and the relative vertex gauge. Left and right multiplications act orthogonally on the ambient space. Define
$$
 L=R K^{d-1}R^*,\qquad \mathcal R=R\otimes R .
$$
The pointwise density $L(Y,Z)^2/\operatorname{Tr}K^{2d}$ is the law of two opposite Gaussian midpoints of a single homogeneous torus. Indeed the two real slabs glue by Gaussian integration. The full doubled midpoint density $P$ is the product of two independent copies of that law.

For a mask $S$ transform two midpoint configurations by leaving both replicas unchanged off $S$ and, on $S$, setting
$$
 (V_S Y)^i_e=\eta^i_v Y^{3-i}_e(\eta^i_w)^{-1}
$$
with independent Haar vertex fields $\eta^1,\eta^2$. This is a measure-preserving orthogonal map, whose inverse has the same law. With $V_S$ also denoting its action on functions,
$$
 M_S=\mathcal R^*(\mathbb E V_S)\mathcal R.                      \tag{3}
$$
Indeed the two independent lower and upper gauge families in the two copies of $\mathcal R$ give two independent straight relative gauges. Conditional on these lower and upper variables the extra two Haar fields give independent crossed relative gauges, with a conditional law independent of the lower and upper fields. Thus all four families are independent, each shared at the vertices as required. Using a swap on the selected edges without the extra partial gauge average need not give (3).

For arbitrary masks $S,U$, possibly on individual links, put $G_{S,U}=\langle W_S,W_U\rangle_{\rm HS}$ and $G_0=G_{\varnothing,\varnothing}=(\operatorname{Tr}K^{2d})^2$. Moving the two $\mathcal R$ factors around each arc by (3) gives the affinity
$$
 \frac{G_{S,U}}{G_0}
   =\mathbb E_V\int \sqrt{P(X)P(VX)}\,dX,                        \tag{4}
$$
where $X$ collects both midpoints of both replicas and $V$ applies independent maps $V_S,V_U$ at the two ends. In particular all the scalar products are nonnegative. Inverses on either end have the same law. No claim about positivity of a fractional-step kernel is needed.

## 3. A uniform price for changing the local pairing

Round each ambient matrix to a nearest element of $G$. This is unique almost everywhere, since squared distance to the compact set is locally Lipschitz and at a differentiability point every minimizer gives the same gradient. Hence the map is measurable up to null sets and equivariant under the left and right group actions almost everywhere. The midpoint law has a Lebesgue density.

Choose distinct spatial plaquettes on the two midpoint layers and let $H(X)$ be the sum of their rounded deficits in **both** replicas. For some fixed $c>0$ and $N$ chosen faces, counted on the two layers before duplicating for replicas,
$$
 \mathbb E_P e^{c\beta H(X)}\le C_G^N .                          \tag{5}
$$
To see this, condition in the glued representation on the two incident link arrays, including their vertex gauges. Each midpoint has law $(x+z)/2+\xi$ in the corresponding frames, with independent density proportional to $e^{-2\beta\|\xi\|^2}$. Its rounding $\widehat Y$ satisfies
$\|\widehat Y-x\|\le\|x-z\|+2\|\xi\|$.
Telescope the product on each face and use $h(g)=\|g-1\|^2/2$. Thus each rounded deficit is bounded by a fixed constant times the underlying spatial deficit at one end, the four crossing deficits and the four squared noise norms. Each term occurs a bounded number of times, and the underlying spatial deficit is frame invariant. Take $c$ small and apply [the exponential moment for distinct homogeneous plaquettes](Wilson-flags.md#2-two-estimates-for-a-fixed-retention-pattern) and the elementary Gaussian moment. This proves (5).

Suppose that on every chosen face the mask at that layer is nonconstant, and on each layer the chosen faces are vertex-disjoint. Conditional on $X$, the transformed rounded holonomies are independent Haar in both replicas. At a vertex where the choice changes, exactly one occurrence of the corresponding extra gauge variable remains in the product. Integrate it while keeping the others fixed. Vertices in the other replica use their own independent gauges. This argument concerns the original average over $V$ before any weighting by the affinity.

Apply Cauchy–Schwarz to (4) with opposite exponential tilts. The two expectations on the right are equal by the change $X\mapsto VX$ and inversion of $V$, giving
$$
 \frac{G_{S,U}}{G_0}\le\mathbb E_{P,V} e^{c\beta(H(X)-H(VX))}
     \le (C_G\beta^{-b})^N .                                   \tag{6}
$$
The last inequality uses (5) and $2N$ one-link Haar integrals bounded by $C_G\beta^{-b/2}$ by faithfulness and local volume. In contrast to a small mixing hypothesis, (6) is uniform over all other choices, with no smallness premise about transmission along either slab.

## 4. Summation over masks and integrated error

Consider a nonconstant block mask $S$. Let $j$ count nearest-neighbor block faces separating different choices. At least $j/3$ of them are normal to one common axis. On the last plane of the preceding block take plaquettes spanning that normal and one fixed transverse axis, keeping both transverse endpoints inside the common face. A transverse edge on each of the two planes has a different choice from its parallel mate. Taking disjoint successive transverse pairs gives at least $B\lfloor B/2\rfloor$ vertex-disjoint tests per such face. Distinct faces of the chosen orientation use disjoint vertices, since parallel interfaces are separated by at least $B$ or have disjoint transverse origin rectangles. Applying (6) on both cuts to $G_{S,S}$ yields
$$
 \frac{\|W_S\|_{\rm HS}}{\sqrt{G_0}}
     \le (C_G\beta^{-b})^{B^2 j/9}.
$$
For $j$ separating faces there are at most $\binom{3m}j 2^{j+1}$ possible masks. Removing $j$ edges from the connected block graph creates at most $j+1$ components, on each of which the bit is constant. Therefore, writing $\mathcal E$ for all links,
$$
 \epsilon_n=\sum_{S\ne\varnothing,\mathcal E}\frac{\|W_S\|_{\rm HS}}{\sqrt{G_0}}
 \le 2\left[(1+2(C_G\beta^{-b})^{B^2/9})^{3m}-1\right]
       =O_G(n^{-100}).                                          \tag{7}
$$
Use $C_G\beta^{-b}\le\beta^{-b/2}$ eventually and $m\le8n^3$. The argument also works for any box side giving the required decay in (7).

Put $s=t/(1-t)\in[0,1]$ and $u=W_\varnothing/\sqrt{G_0}$. After scalar removal the vector to normalize is
$$
 A(s)+E(s),\qquad A(s)=u+s^m uJ,\qquad
 E(s)=\sum_{S\ne\varnothing,\mathcal E}s^{k(S)} W_S/\sqrt{G_0}.
$$
The uniform error and the integral of $\|E'\|$ are each at most $\epsilon_n$ because the individual scalar coefficients increase from zero to one. Along every segment $A+\theta E$, $0\le\theta\le1$, the norm is at least one by nonnegativity of scalar products. The first and second derivatives of normalization $x\mapsto x/\|x\|$ have bounded operator norms there, and $\int\|A'\|=1$. Consequently normalizing the perturbed vector changes the integrated odd length by at most $C\epsilon_n$. The normalized $A$ is a reparametrized [global path](Wilson-swap.md#4-price-of-locality-and-a-falsification-experiment). Its odd part decreases along a fixed ray from $Qu$ to zero. Its length is $\|Qu\|=\sqrt{(1-e^{-p})/2}$. The actual end at $s=1$ is even by the complement symmetry. This proves (1), including the lower bound by distance.

At $s=1$ the total weight of pairs with a nonconstant mask, divided by $G_0$, is at most $4\epsilon_n+\epsilon_n^2$ by Cauchy–Schwarz. Constant pairs have relative weights $1,e^{-p},e^{-p},1$ by gluing. Simultaneous complementation fixes the law, so each sign has mean zero. This proves (2).

## 5. What the signal would have to satisfy

If the correlation in (2) is at most $1/4+o(1)$ then $p\le\log(5/3)+o(1)$. Let $1=x_0>x_1\ge\cdots$ be the eigenvalues of $K^d$ in Perron units, $a_2=\sum_{i>0}x_i^2$. Since $p$ is minus log purity, $p\ge\log(1+a_2)$, hence $a_2<1$ eventually. Now
$$
 e^p=\frac{(1+a_2)^2}{1+\sum_{i>0}x_i^4}
 \ge \frac{(1+a_2)^2}{1+a_2^2},
$$
increasing on $[0,1]$. Thus
$$
 \left(\sum_{i>0}x_i^{32}\right)^{1/32}
 \le\sqrt{a_2}\le(\sqrt5-1)/2+o(1)<0.66.
$$
This controls the [homogeneous endpoint](Wilson-flow.md#1-a-one-sided-budget-of-two-thirds) directly, without estimating the variation of the spatial-collar path. The four directional defects at period $n$ sum with weights $8,4,2,1$ to at most $30(0.66)^{32}<2^{-10}$. Use the [one-box theorem](Wilson-interfaces.md#3-one-small-defect-suffices-in-four-dimensions) with the inherited coupling and its order of limits.

The price of changing a pairing inside a slice and the price of transmitting it between slices are different. Equations (6)–(7) bound the former. The almost constant label on each cut can still be correlated with its opposite. Measuring one small box is sufficient in this weighted experiment precisely because the measurements on its neighbors almost always agree. It would be circular to infer small opposite covariance just from this agreement.

[Finite checks](checks/check_wilson_patches.py) cover the four relative gauges on a nonabelian finite group, Gaussian splitting, disjoint face tests and normalized odd lengths.
