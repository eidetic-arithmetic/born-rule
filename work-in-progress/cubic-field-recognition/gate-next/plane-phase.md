# The negative unary phase in the plane

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Unary phases](unary-orders.md#what-a-unary-phase-requires) · [Gate and circuit conventions](mixed-erasures.md) · [Exact checks](check_plane_phase.py)

## The signed classification

Let $\theta>1$ solve $\theta^3=\theta^2+1$, let $K=\mathbb Q(\theta)$ and $\mathcal O=\mathbb Z[\theta]$, and write $\sigma,\tau$ for the real embedding and one nonreal embedding. Put
$$
 a=\theta^3,\qquad b=-\theta^2,\qquad c=\theta^4,\qquad
 D=a-b,\qquad r=\theta^{-1}.
$$
In dimension two $S$ interchanges coordinates and $R$ negates the first. Use the standard gate on $\mathcal O^2$ with rotated inputs $X=Sx,\ Y=Ry$ and outputs
$$
             L(X,Y)=(aX+bY,\ bX+aY,\ c(X-Y)).
$$

**Theorem.** Consider complex readings on all continuations of any single list, with uniformly bounded sum of absolute values. Assume the zero and simultaneous equality rules, interchange of disjoint steps, and conservation of the single operated total. If each unary split in either slot negates every spectator reading, then at each history the readings are a common multiple of
$$
                  A(X)=\frac{\operatorname{Im}(\overline{\tau X_1}\,\tau X_2)}
                                  {\operatorname{Im}\tau\theta}.
$$
The multiple may depend on the history. There is no condition on spectators under a mixed gate.

This proves the [unary product theorem in the plane](#products-on-unary-gates) by the zero-total incidence identity. The signed theorem itself allows nonzero readings. For instance $(-1)^n A(X)$ works after $n$ gates with at least one nonzero input, counting each such gate once.

### Reading in the rotated coordinates

Multiply each reading by $(-1)^n$ from a fixed base. Write $F(X)$ for the resulting reading at a given history. Unary spectators are protected and each operated sum reverses. By the [unary character argument](unary-orders.md#what-a-unary-phase-requires) the character here is the determinant on the signed permutations $\Gamma=\langle S,R\rangle$. The [scalar comparison with the two signs cancelled](unary-orders.md#eliminating-the-common-negative-phase-above-dimension-two) applies before its support argument, equally in dimension two. Thus on coexisting wires
$$
                F(tPX)=|\tau t|^2\det(P) F(X)
               \qquad(t\in K^\times,\ P\in\Gamma).                 \tag{1}
$$
Indeed the slot rotations each have character $-1$ and the operated total reverses, so the [scalar preparation and binomial proof](mixed-erasures.md#a-binomial-comparison) has its original signs. It also gives the following preparation. From a wire $X$ one can make $mX$ for any $0\ne m\in\mathcal O$ up to a power of $\theta$, retaining a representative and preserving its reading in the original scale and orientation. This statement concerns the represented class alone.

At any one history use (1) to evaluate $F$ on all field multiples and signed permutations of represented vectors. Any ambiguity from a determinant-minus-one stabilizer forces zero by the character rule, since such a reflection has eigenvalues $\pm1$. In particular axes and the two diagonals read zero. The area $A$ transforms by the same rule. For a gate whose rotated inputs are $X,Y$, (1) and the reversal of the operated sum give
$$
                F_{\rm before}(X)+F_{\rm before}(Y)
                     =\sum_{Z\in L(X,Y)} F_{\rm after}(Z).         \tag{2}
$$
The same identity holds for $A$ by orthonormality of the coefficient columns at $\tau$. No value on another wire is presumed constant in (2).

For the rest of the proof a **representative** of $X$ means an actual wire $\theta^k P X$ with $k\in\mathbb Z$ and $P\in\Gamma$. This distinction matters because (1) compares readings on arbitrary field multiples, while unary preparation only supplies powers and rotations. By [unary reachability](vector-extreme.md#a-product-of-disjoint-differences) we can undo both slot rotations and reach one sufficiently high common power from separate representatives, which cancels from (2). Unary preparation preserves the represented readings by (1) and the operated equation. This supplies any finite number of disjoint tests while leaving a fixed spare of positive weight, obtained before making the additional copies.

## Two different uses of a mixed gate

Write $B=(1,\theta)$, so $A(B)=1$. When $sB$ is represented, $s\in K^\times$, let $C$ be its current ratio $F(sB)/A(sB)$. We work first at a fixed common scale, omitting the scale from the labels and dividing all readings by its squared marked modulus. In these units the desired reading on $X$ is $C A(X)$. Call a label *calibrated* if it has this reading. A list of specified representatives can guarantee calibration at every history where all of them are present. We retain spares of those representatives whenever we use such a guarantee. The number $C$ itself may change.

### Preparing a new label

Suppose a gate $g$ with calibrated inputs produces $X$ and two calibrated labels. Suppose a gate $h$ takes $X$ and a calibrated label to three calibrated labels. Here and below the other labels are guaranteed by old representatives, some of which can be zero. Let $G,H$ be the respective total input areas. We require
$$
                       G\ne0,\qquad 0\le H/G<1.                    \tag{3}
$$
In particular the signs of the individual output areas are unrestricted.

First suppose $X$ is present as well. Keep the old representatives, $X$ and a reference spare. Prepare disjoint copies of both gates. On the rectangular array with $i$ uses of $g$ and $j$ of $h$, write $C_{ij}$ for the reference ratio and $F_{ij}$ for the reading of $X$ in the chosen scale. By interchange and (2),
$$
 \begin{split}
 G C_{ij}&=F_{i+1,j}+(G-A(X))C_{i+1,j},\\
 H C_{i,j+1}&=F_{ij}+(H-A(X))C_{ij}.
 \end{split}
$$
If $H=0$ the second equation gives the claim. Otherwise put $p=H/G$. Eliminating $F$ gives
$$
                 C_{ij}=(1-p)C_{i+1,j}+p C_{i+1,j+1}.
$$
For $N$ copies of $g$ and $N+1$ of $h$, iteration from $(0,0)$ and $(0,1)$ gives the same final row averaged against a binomial law and its unit translate. The sum of absolute differences of these weights is twice the largest atom, tending to zero. The fixed spare and bounded variation bound every $C_{ij}$ independently of $N$. The second equation now gives $F_{00}=A(X)C_{00}$, since the initial unary preparations preserve both values.

This proves the enlarged guarantee wherever the old representatives and $X$ are present. To create $X$ from the old representatives simply apply $g$. At its end all three outputs are calibrated by the enlarged guarantee. Since $G\ne0$, (2) preserves $C$ through this preparation.

### The first axis and diagonal

Take $B_3=(1,\theta^3)$ and $E=\theta+\theta^2$. The first comparison uses only $B$ as a source. Its two gates are
$$
 \begin{split}
     L(B,rSB)&=(B_3,(1,-1),(0,E)),\\
     L(B_3,\theta^3 B)&=(-E(1,0),\ (2+\theta+2\theta^2)(1,1),
                            \ -\theta^5 SB).
 \end{split}
$$
The other outputs are on axes, diagonals or the reference class. Here $G=A(B_3)=1-\theta$ and $H/G=1-r$. The preceding comparison applies even before we have any axes or diagonals reserved, since they always read zero. This prepares the first axis and diagonal preserving $C$.

From $sB$, scalar preparation supplies $msB$ for every nonzero integral $m$, always up to unary powers. Apply the first gate at this scale to obtain the axis $Ems(0,1)$, and at scale $Ems$ to obtain the diagonal $Ems(1,-1)$. Thus at the **common scale $Es$** we can prepare all integral labels on axes, diagonals and the signed permutations of the line of $B$, preserving $C$. Call these the starting labels. They are calibrated whenever present with the reference.

### Recovering an earlier reading

The arithmetic below proves two separate assertions.

1. At scale $Es$ any finite list of integral labels can be prepared from $sB$, preserving $C$, and left calibrated with the necessary spares. The calibration holds at every history retaining the spares, with the then current $C$.
2. From these starting labels every other integral $X$ can be reached in an induction where its step provides a gate $h_0$ with rotated inputs
   $$
                 X,\ \theta^k P B
                 \quad\text{or}\quad X,\ \theta^k P X
                 \qquad (P\in\Gamma).
   $$
   All outputs are earlier in this induction. In the second case $1+r^k\det(P)\ne0$.

Here is why we use both assertions. At a history with $sB$ and $sX$ present, we want calibration at scale $s$ with no extra spares assumed. Induct by assertion 2. Reserve $h_0$ at scale $s$, using only unary copies. The sum on its inputs in these units has the form
$$
                         eF(X)+dC,\qquad e\ne0,
$$
with $e=1$ in the first case and $d=0$ in the second. The area sum is $J=eA(X)+d$. The outputs after the gate are calibrated by induction, keeping a reference spare. Thus the input sum equals $J$ times the new ratio. If $J=0$ this gives calibration immediately.

Otherwise use assertion 1 on a disjoint copy of $sB$ to prepare $EsX$ and its spares. If this preparation goes first it preserves $C$ and calibrates the original $sX$ by (1). Now $h_0$ also preserves $C$ because $J\ne0$ and its outputs are calibrated. In the reverse order the preparation preserves the ratio obtained just after $h_0$. Interchange identifies the final ratios, proving that $h_0$ alone preserved $C$. Hence $F(X)=C A(X)$ in these units. This proves calibration whenever $sB,sX$ are present.

## The two arithmetic inductions

Use classes up to signed permutations and powers of $\theta$. For $0\ne X\in\mathcal O^2$ put
$$
       h(X)=\|\sigma X\|_\infty\, \|\tau X\|_2^2 .
$$
This is invariant under the stated operations since $|\tau\theta|^2=r$. Normalize by them to
$$
            \sigma X=(u,v),\qquad 1\le u<\theta,\qquad 0\le v\le u.
$$
Only finitely many normalized vectors have height below any bound, by the lattice of the three embeddings. Put $h(0)=0$. All the tests below transport under the same signed permutation and power on every label in a gate. Area sums then change by the same nonzero factor.

For preparation use the following two gates, with $T,Y$ chosen from earlier labels.
$$
\begin{array}{c|c|c}
 &\text{rotated inputs}&\text{outputs}\\ \hline
 g & X+bT,\ X-aT & X,\ X-DT,\ cT\\
 h & X,\ Y       & aX+bY,\ bX+aY,\ c(X-Y)
\end{array}
$$
Require both inputs of $g$ nonzero and all labels other than the indicated $X$ earlier. Check (3) with
$$
          G=A(X)+A(X-DT)+A(cT),\qquad H=A(X)+A(Y).
$$
These conditions give assertion 1 by [the comparison](#preparing-a-new-label). For a given finite request take all the finitely many earlier representatives required recursively, and keep them as spares. A power of $\theta$ or a signed permutation of a representative suffices throughout. The recovery induction uses its own order and the gates in assertion 2.

### Height through 600

The [integer check](check_plane_phase.py) uses the following finite algorithm. The coordinates $m+n\theta+l\theta^2$ of every normalized vector through height 600 have $|m|,|n|,|l|\le38$. Indeed the real value is at most $\theta$ in modulus and the nonreal values are at most $\sqrt{600}$. Interpolation at the three roots $z$ of $f(t)=t^3-t^2-1$ uses the polynomials
$$
              \frac{t^2+(z-1)t+z^2-z}{f'(z)}.
$$
All numerator coefficients have modulus at most $1.5$ and all denominators have modulus greater than $2.1$, as in the [scalar box bound](mixed-erasures.md#the-two-arithmetic-gates). This gives the stated box. The check enumerates coordinates first and then normalized pairs. It compares elements of $K$ by integral intervals at $\theta$, testing exact zero separately. For $z=\tau\theta$, the identities $z+\bar z=1-\theta$ and $z\bar z=r$ evaluate both squared moduli and $A$ inside $K$.

There are 87,718 normalized nonzero vectors through height 600 and 223 through height 30. For the latter, start with zero and the 26 starting labels. At each round add every still missing vector for which the indicated gate tests succeed with earlier labels. The counts exclude zero.

| Induction | Starting | Numbers added in successive rounds |
|---|---:|---|
| Preparation | 26 | 7, 32, 146, 12 |
| Recovery | 26 | 2, 6, 12, 28, 57, 77, 15 |

For preparation try $T,Y$ among signed permutations of $\theta^k Z$ for earlier normalized nonzero $Z$ of height below 10 and $-6\le k\le1$. For recovery try $-7\le k\le6$ on $B$ and $0<|k|\le6$ on $X$. The check requires membership of every earlier label in the current set after normalization.

For $30<h(X)\le600$ both tests use strictly smaller heights. Write $p_j=\theta^{-j}$. For recovery it suffices to try second inputs
$$
       (p_1,p_2),\ (p_2,p_1),\ (1,p_1),\ (p_3,p_2).
$$
For preparation try $Y$ among
$$
       (p_1,p_1),\ (p_1,0),\ (p_3,-p_3),\ (1,1),\ (1,0)
$$
and $T$ among $(p_j,p_j),(p_j,0)$ for $j=3,4,5$ and $(p_4,p_5)$. These $Y$ have zero area. The check finds $T$ with $A(X-DT)+A(cT)$ nonzero and of the same sign as $A(X)$ whenever $A(X)\ne0$. This gives (3), including $H=0$ when $A(X)=0$.

### Above height 600

Let $\kappa=421/500$ and put $W=(1,0)$ for $v\le\kappa$, $W=(1,1)$ otherwise. Use the recovery input $(p_1,p_2)=p_2 SB$. For preparation take
$$
                  Y=p_1 W,\qquad T=p_j W,\quad j=3,4,5.
$$
All three choices give strict height descent. Here are the estimates including the finite endpoint calculation.

For $X-mT$, $m\in\{-b,a,D\}$, the height ratio to $X$ is bounded above by
$$
        \frac{\|\sigma(X-mT)\|_\infty}{u}
        \left(1+|\tau m|\,\|\tau T\|_2\sqrt{u/600}\right)^2 .
$$
For an output $pX+qY'$ of either gate with $Y'=Y$ or $(p_1,p_2)$ the corresponding bound is
$$
        \frac{\|\sigma(pX+qY')\|_\infty}{u}
        \left(|\tau p|+|\tau q|\,\|\tau Y'\|_2\sqrt{\theta/600}\right)^2 .
$$
Both follow by the triangle inequality and $\|\tau X\|_2^2>600/u$. The auxiliary labels $T,Y$ have height at most two, the recovery input has height $1+\theta$, and $cT$ has the height of $T$. The two inputs of $g$ cannot be zero since $a,b$ are signed powers.

It suffices in each region to test $u=1,\theta$ and both endpoints of its $v$ interval, $[0,\kappa]$ or $[\kappa,u]$. First take endpoints in $v$ by convexity. In the second bound each coordinate divided by $u$ is then affine in $1/u$ before taking absolute values. In the first bound a constant absolute coordinate gives a decreasing function of $u$ after multiplication by $(1+K\sqrt u)^2/u$ with $K\ge0$. For a coordinate $u-d$ with $d\ge0$, its positive part after this multiplication is increasing, and the negative part in absolute value is decreasing. Thus both maxima occur at endpoints. The [120 exact endpoint tests](check_plane_phase.py) give strict bounds below one. They compare $L(\sqrt P+\sqrt Q)^2<600u$ by checking that $600u-L(P+Q)$ is positive and its square exceeds $4L^2PQ$.

It remains to choose the sign for (3). Since $T$ is a multiple of a real coordinate vector or diagonal,
$$
       A(cT)=0,\qquad A(X-DT)= A(X)-\ell((\tau\theta)^{-j})
$$
for a real linear functional $\ell$ on $\mathbb C$. In fact, up to the denominator $\operatorname{Im}\tau\theta$, it takes $z$ to
$$
           \operatorname{Im}\!\left(\tau D\, z\,
           (\overline{\tau X_1} W_2-\overline{\tau X_2}W_1)\right).
$$
It is nonzero unless $X$ lies on the line of $W$, already a starting label. The three complex arguments for $j=3,4,5$ have successive angular separations $\phi=|\arg\tau\theta|\in(\pi/2,2\pi/3)$, and the third circular gap is $2\pi-2\phi<\pi$. Thus $\ell$ takes both signs. Choose its sign opposite to $A(X)$ when that is nonzero, and either strict sign otherwise. This proves (3). The two inductions are complete.

## Removing the reference

We now know proportionality on $sX$ whenever $sB$ is present and $X$ integral. Given an arbitrary other wire $y$, choose $0\ne m\in\mathcal O$ with $my=sX$ integral in these units. Prepare $my$ from $y$ by scalar preparation, preserving the reading on $y$. At its end $y$ is calibrated by (1). This already proves the assertion when $A(y)=0$. Otherwise compare with the disjoint preparation of $EsX$ from $sB$, which preserves the reference ratio. Each preparation alone calibrates $y$ at its end, and the combined list also has calibration by the presence of $sX$ up to unary powers. In the two orders the final ratio therefore equals respectively the original ratio on $y$ and the original reference ratio. This proves the theorem whenever a reference is present.

Finally put $J=RS$. Given a nonzero $x$ outside the reference class, $x,Jx$ form a $K$-basis since $K$ embeds in $\mathbb R$ and $J^2=-I$. Choose nonzero $\alpha,\beta\in\mathcal O$ so $\alpha x-\beta Jx$ lies on the line of $B$, by clearing denominators. On copies of $x$ make these scalar preparations and apply $L(\alpha x,\beta Jx)$. Its third output supplies a reference. By (1) and (2) its input sum is
$$
       (|\tau\alpha|^2+|\tau\beta|^2)F(x)
$$
in the original scale, since $\det J=1$ and the preparations preserve the reading in that class. The output sum is the same positive factor times $A(x)$ times the new reference ratio. This proves zero on every wire of zero area. For two wires of nonzero area compare the two disjoint reference creations in opposite orders. Once a reference is present the second creation preserves its common ratio, since it preserves the ratio on its own selected class by the displayed calculation. Interchange proves equality of the two initial ratios. This proves the signed theorem. $\square$

## Products on unary gates

**Corollary.** In dimension two the [unary product theorem](unary-orders.md#periods-in-the-number-of-unary-splits) holds with any finite list of multipliers that are zero or of modulus one, even chosen separately for the two slots. Mixed gates still require only the original single operated total.

Indeed a factor erasing just one slot is removed by the [one unary erasure argument](vector-extreme.md#exactly-one-unary-type-erases). Both $S$ and $R$ are involutions, so the [character and unequal-phase tests](unary-orders.md#what-a-unary-phase-requires) remove all remaining nonzero phases except the common $1$ and $-1$. For the latter use the [interpolation on faces with pending erasures](vector-extreme.md#what-remains-for-arbitrary-finite-counters), taking **all** pending and extra gates unary. The only classification it uses for a parity factor is a common multiple of $A$ on the present complement, now proved above. The zero total is that of the ordinary difference before reserving erasures. Splitting a wire of nonzero area supplies arbitrarily many nonzero weights for the [subset incidence identity](disjoint-total.md#removing-the-factors), since each child has nonzero area. This removes each parity factor. [Ordinary differences with unary erasures](unary-orders.md#removing-the-factors) finish the proof. $\square$
