# Sharp Born stability from a combined total, even with circuit memory

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

[Original relative theorem](relative.md#the-experiment-and-the-bounds) · [Subsequent aggregate theorem](relative-aggregate.md#a-comparison-at-the-first-repeated-remainder) · [History convention](causal-histories.md#experiment-and-result)

The combined test gives the same sharp total variation bound as the full comparisons. Two steps close the questions left in [db2b7f0](https://github.com/Jason1649/Math/commit/db2b7f0da2fddec05e0ccf6380b0065a57a5c8d1). First split **both** entries for the same number of generations. A change in a spectator is multiplied by the number of generations, while the error in comparing the two families of leaves is charged only once. Second, build a sequence of intermediate sizes **from the smaller scales upwards**. After each stage keep the total of the completed part and distribute it in Born proportions for bookkeeping. This avoids summing a worst-case cumulative error over all cutoffs.

## Experiment and conclusions

Let $\theta>1$ satisfy $\theta^3=\theta^2+1$, let $\mathcal O=\mathbb Z[\theta]$, and use the nonreal embedding $\tau$ of $K=\mathbb Q(\theta)$. Write $|x|=\|\tau x\|$ on $\mathcal O^d$. Set $a=\theta^3$, $b=-\theta^2$, $c=\theta^4$. With $S$ the coordinate cycle and $R$ the first sign change, use
$$
 G(x,y)=(aSx+bRy,\ bSx+aRy,\ c(Sx-Ry)).
$$
At every forward history from any one nonzero list give a probability distribution on occurrences. Zeros have zero mass and are free to insert or delete. Ignore all-zero gates. Reorderings carry readings along, equal simultaneous labels read equally, and disjoint gates can be interchanged with subsequent uses transported. There need be no identification of distinct histories ending in the same list. Actual-list laws are included.

Write $i$ for the split $G(0,x_i)$ and $g$ for any one gate on a block $A$ disjoint from $i$. A prime denotes all outputs of an operation. Require only
$$
   P_{igH}(A'\cup i')\ \in\ e^{\pm\delta}\big(P_H(A)+p_H(i)\big),       \tag{1}
$$
where the notation means the closed interval between the two products. Padded zeros are allowed, so (1) includes the single operated total. All tests are local. There is no error assumption for a large parallel layer.

**Theorem.** For sufficiently small $\delta\ge0$ the following hold with effective constants depending only on $d$.

* For every spectator $j$ of $g$,
  $$
       |p_{gH}(j)-p_H(j)|\le C_d\delta\big(P_H(A)+p_H(j)\big).       \tag{2}
  $$
* For $0<|x|$ and $|y|\le |x|$ in the same list,
  $$
       |p(y)-r p(x)|\le C_d\delta p(x),\qquad r=|y|^2/|x|^2.        \tag{3}
  $$
* For $n\ge2$ nonzero entries with normalized Born weights $q$,
  $$
             \|p-q\|_{\rm TV}\le C_d\min(1,\delta\log n).            \tag{4}
  $$
  The worst order in (4) is sharp, including for actual-list laws defined on the entire lattice. The bound extends to all $\delta$ by increasing the constant. One nonzero entry is exact.

Neither the preparation height nor the history length enters the bounds. The additive scale in (3) is essential. Even positivity on nonzero entries can fail. In particular the logarithmic odds theorem of [315093a](https://github.com/Jason1649/Math/commit/315093a3f27953efacfb502f833641d56df4e9cf) needs more information than (1).

## Matched generations

All suprema below may be taken within one given law over all its forward histories. Define
$$
 K_H(i,j)=p_{iH}(j)-p_H(j),\qquad
 k_*=\sup \frac{|K_H(i,j)|}{p_H(i)+p_H(j)},\qquad
 D=\sup_{0<|x|,\ |y|\le|x|}\frac{|p(y)-r p(x)|}{p(x)+p(y)} .
$$
Use distinct slots, omitting zero denominators. In particular $D\le1$. A fresh split at $j$ done last in (1) gives
$$
       p_{gH}(j)\le e^{2\delta}(P_H(A)+p_H(j)).
$$
Thus all omitted zero-mass cases for $K$ vanish, and in any fixed finite circuit on a bounded number of active inputs of initial mass $m$, every active mass is $O_{\rm circuit}(m)$ for $\delta\le1$. This includes extensions used to compare disjoint operations. A single or combined test in this experiment has additive error $O_{\rm circuit}(\delta m)$.

For clarity the next identities within such a fixed experiment are written modulo $O_{\rm circuit}(\delta m)$. They do not use normalization on the active portion. Taking opposite last splits in (1) gives
$$
             K(i,j)+K(j,i)\simeq0.
$$
The difference $K_{hH}(i,j)-K_H(i,j)$ for a third split $h$ is symmetric in $h,i$ by commutation and skew in $i,j$ modulo the same errors. Interchanging the first two arguments and then the last two, three times, changes its sign and restores the triple. Hence the difference is negligible. Also
$$
             \sum_{u\in i'} K_{iH}(u,j)\simeq K_H(i,j).            \tag{5}
$$
Indeed by skew symmetry the left side is the negative change in the mass of $i'$ under splitting $j$. Compute that change by doing $i$ last at both endpoints and use skew symmetry again. The assertion in the second variable follows too. For a general gate, opposite last operations give
$$
                p_{gH}(j)-p_H(j)\simeq\sum_{i\in A}K_H(i,j).       \tag{6}
$$
In (6) one can take $m=P_H(A)+p_H(j)$ and the constant is absolute.

Start with $x,y$ as in (3), $m=p(x)+p(y)$, $K=K_H(x,y)$, using labels to indicate the chosen slots. Split both families through $M$ full generations by the designated split, for any **fixed** positive integer $M$. Write $X_M,Y_M$ for the two resulting totals. Then
$$
  X_M=p(x)-MK+O_M(\delta m),\qquad
  Y_M=p(y)+MK+O_M(\delta m).                                     \tag{7}
$$
To check a single generation, do each leaf's split last to evaluate its output block. Its mass is the old leaf mass plus the sum of the changes caused by the other leaves, up to the stated errors, by third-split invariance. Within each family the ordered pairs cancel by skew symmetry. Across families the sum of $K$ from the first to the second is the original $K$ by (5) in both variables and third-split invariance. This proves (7) inductively. The calculation uses finitely many rows for each $M$ and charges no error per passive wire.

Leaves with the same address have exactly the original squared-size ratio $r$, since each split daughter is a common scalar times an isometry. Therefore
$$
 |Y_M-rX_M|\le D(X_M+Y_M),\qquad |p(y)-r p(x)|\le Dm.
$$
Subtract, use (7) and $1+r\ge1$, and exchange the initial slots by skew symmetry if necessary. We obtain
$$
                  k_*\le 2D/M+C_M\delta.                          \tag{8}
$$
Here the coefficient of $D/M$ is independent of $M$. This is why matching the two sets of leaves matters. In particular $\epsilon=\delta+k_*$ is uniformly small for sufficiently small $\delta$, first taking $M$ large using $D\le1$. We will prove
$$
                        D\le C_d\epsilon                          \tag{9}
$$
with a constant independent of $M$. Then one **fixed** $M>4C_d$ in (8) gives $k_*=O_d(\delta)$, with no need to control the growth of $C_M$. Equation (6) proves (2), and (9) gives (3) by absorbing the second probability on the right.

## What the signed probes require

Here are details of the audit of [the original finite-probe argument](relative.md#a-fixed-number-of-active-inputs) and the modification needed for (9). From (6) we have spectator error $O(\epsilon(P(A)+p(j)))$. On a fixed circuit on a bounded number of initial slots of mass $m$, each internal spectator error is $O_{\rm circuit}(\epsilon m)$, and the total on the active wires is $m+O_{\rm circuit}(\epsilon m)$. We retain every unselected output, even after declaring it passive.

For now assume a second disjoint identical tuple is present. For $l\le3$ active inputs use as formal start the $l$ consecutive $d$-row blocks of $I_{ld}$. A formal output $B$ evaluates on the stacked labels by matrix multiplication. Write
$$
          h_H(B)=\operatorname{tr}\big(H(\tau B)^*\tau B\big).
$$
On fixed finite sets of probes the following conclusions hold.

1. The readings are approximable to any prescribed accuracy $\eta m$ by one $h_H$ with $H\ge0$, $\operatorname{tr}H=m$, for sufficiently small $\epsilon$.
2. A fixed linear reconstruction gives a possibly indefinite Hermitian $H$ of norm $O_d(m)$ with errors $O_{\rm probes}(\epsilon m)$. For selected outputs with stacked transformation $P$ and with a new twin, the reconstructed matrix satisfies
   $$
           H_{\rm new}=(\tau P)H(\tau P)^*+O_P(\epsilon m).         \tag{10}
   $$

To identify two readings of a common formal label, run either circuit on the first tuple and a fixed circuit giving the label on its twin. Equality in the simultaneous distribution, together with either order of execution, costs $O_{\rm circuits}(\epsilon m)$ since the two tuples initially have equal mass. This also handles identifications after evaluation at actual zeros. For $m>0$ divide by $m$ and take a diagonal limit as $\epsilon\to0$. The resulting exact normalized readings on formal labels satisfy the [matrix theorem](2026-12-26-three-sharp.md#why-the-weights-are-quadratic), proving the first assertion. Zero initial mass propagates directly.

For the linear estimate use signed unnormalized formal laws with exact spectator, operated, null and common-label equations. We detail the algebra because an estimate obtained by compactness alone here would lose the final rate.

* Let $M_0$ be the additive lattice generated by reachable formal labels. The split letters are integral automorphisms on it, since each is unimodular on the ambient lattice and its inverse is an integer polynomial in it. Two second-slot levels give the scalar column $(-\theta)^j$, $4\le j\le8$, of multiplicities $(1,2,3,2,1)$. Consecutive letters and inverses recover the unit action. Shifts and conjugates of $(I-R)/2$ give all matrix units over the rational span, which is the full matrix space over $K$.
* The [simultaneous construction](2026-12-26-three-sharp.md#one-functional-equation-on-an-entire-lattice) uses the selected difference $\theta^{6d+1}(x-y)$, exponent-6 copies and padding by exponents 4 and 5. Thus for any finite set of lattice arguments, multiplication by any sufficiently long scalar word makes them simultaneously available. Summing over indexed words extends the signed reading to $F$ on $M_0$, independently of length by refinement. For gate rows $(A_i,B_i)$ it satisfies $F(x)+F(y)=\sum_iF(A_ix+B_iy)$. Apply the three differences $(v,-B_i^{-1}A_iv)$ and then $(v,0)$ to get $\Delta_v^4F(x)=0$. Coordinate interpolation and restriction to lines give total degree at most three in rational coordinates. No positivity is needed. Conversely these polynomial identities and $F(0)=0$ suffice. The extension shows injectivity of restriction to reachable labels.
* On this finite-dimensional space the substitution $-\theta$ is diagonalizable in embedding monomials. Its eigenvalues $u$ are products of one to three conjugates of $-\theta$ and satisfy $\sum_{j=4}^8 b_j u^j=1$ for the multiplicities above. With $\nu=\theta^{-1}=|\tau\theta|^2$, the triangle inequality excludes $|u|<\nu$ and forces $u=\nu$ on the boundary. Between $\nu$ and 1 only a single nonreal factor is possible, excluded by conjugating to $-\theta$ where the sum is $(1-\theta^4)^2\ne1$. At $\nu$ only conjugate pairs occur. The one-input equations impose $S,R$ invariance, giving exactly $h_H$ by sign changes and cycling. Thus $T:F(B)\mapsto F(\theta^6 B)$ has bounded inverse powers off the Hermitian summand.
* Choose finitely many determining readings and a linear left inverse. Each exact identity expressing another reading is a finite linear combination of the defining rows. Otherwise a linear functional on the space of finite rows annihilating their span and separating this identity would give a violating signed law. The measured reconstruction $\widehat F$ therefore has norm $O_d(m)$ and predicts each fixed probe to $O_{\rm probes}(\epsilon m)$. Retain one exponent-6 copy of each input, repeating on the twin. The first tuple's mass becomes at most $(1/3+O_d(\epsilon))m$ by three identical copies on its side. Operations on the twin can be postponed past any fixed first-side probes at cost $O_{\rm probes}(\epsilon m)$. Hence $\widehat F'=T\widehat F+O_d(\epsilon m)$. Iterate with $m'\le m/2$. Solving backwards on the complementary summand costs a convergent geometric sum $O_d(\epsilon m)$. Projecting onto the Hermitian part now gives the second assertion. For (10) the new probes are precisely old probes with formal labels $BP$, up to the same postponement error.

All linear algebra can be done over real algebraic numbers, finding finite certificates by enumeration. For the positive approximation one may search increasing finite depths with decreasing rational error allowances, using real closed field tests after setting $m=1$. Include the fixed-depth active bounds and common-label estimates, or the two actual formal copies and their test inequalities. Compactness with a smaller target accuracy ensures termination. All circuits used for a single step below are chosen before making $\epsilon$ small.

## Arithmetic transport with memory

We adapt [the repeated remainder proof](relative-aggregate.md#a-comparison-at-the-first-repeated-remainder). Work first with a twinned pair. Choose $U_0$ equal to $\sqrt r$ times a unitary carrying the direction of $\tau x$ to that of $\tau y$, taking $U_0=0$ for $y=0$. Choose even $k$ with $z=\tau(\theta^k)$ and $\lambda=|z|\le1/4$. Use a finite $\lambda$-net of the closed operator unit ball with centres $\tau T$ of norm at most $5/4$, $T\in 2M_d(\mathcal O)$. Such nets exist since the contracting unit scales the plane lattice generated by $2,2\tau\theta$ arbitrarily finely. Put
$$
 U_{i+1}=z^{-1}(U_i-\tau T_i),\qquad
 y_{i+1}=\theta^{-k}(y_i-T_i x),\qquad y_0=y.
$$
Then $\|U_i\|\le1$, $\tau y_i=U_i\tau x$. All remainders lie in the lattice, are bounded at the marked place and are bounded at the real place by an affine contraction with bounded translations for fixed $x$. Discreteness of the joint embedding gives $y_i=y_j$ for some $i<j$.

For one digit use the selected transformation
$$
          (x,y_l)\longmapsto (s x,h(y_l-T_l x)),\qquad
              h=\theta^e,\quad s=h\theta^k ,
$$
where $e$ is a fixed large even exponent. If carrying a reference, multiply it by $s$ too. These are the [bounded circuits](relative.md#making-bounded-operations-on-two-labels). In detail, $2E_{ij}$ is a difference of signed permutations from $S,R$. Expand the finitely many digits in these permutations and powers of $\theta$. Start with sufficiently many equal exponent-6 copies, implement words in $S,R$ by the $a$ branches, pad each term by exponents 4 and 5, and use a full difference tree with enough slots of either sign. Its common exponent is $(6d+1)$ times its depth. Choose $e$ large enough to absorb all fixed exponents, placing each term according to its sign after padding. Separate copies give $s x$ and the reference. Run every step on both tuples, leaving the next selected tuples twinned.

Here is the uniform preliminary estimate, with no assumption that the smaller probability survives a step. Write $u,v,w$ for the first, second and reference probabilities on one side, omitting $w$ until needed. For $v>0,\ u\le v/4,\ w\le 11v/10$, put $\beta=|\tau h|^2$. The probe estimates give
$$
 u'\le\beta(\lambda^2 u+.001v),\quad
 w'\le\beta(\lambda^2 w+.001v),\quad
 v'\ge\beta v/8.                                                   \tag{11}
$$
The first two follow from the linear estimates. For the third, the positive model gives Hilbert-Schmidt norms $\|(\tau B)H^{1/2}\|_{\rm HS}$ for square roots. The reverse triangle inequality gives a limiting lower bound $(1-5/8)^2=9/64$ in units of $\beta v$. There is a strict margin over $1/8$, since the tuple mass is at most $2.35v$ and the finitely many circuit scales are fixed. In particular $u'/v'<1/7$ and $w'/v'<3/5$.

If initially $v>9u$, iterate up to $i$. There $u/v\le1/7$. On each side apply the two-level scalar column to both entries, retaining one exponent-6 copy of the first and two of the second. Their common scaling and the probe estimates give $u/v\le1/4$ and $w=v>0$ in the newly selected triple. Continue to $j$. Now the second and reference labels coincide, having received the same total scalar and starting and ending with the same remainder. Their readings violate (11). Thus $p(y)\le9p(x)$ for every twinned pair with $|y|\le|x|$. It was enough to use a uniform invariant inequality for one step, however late the return.

If $p(x)>0$, at each step of the pair iteration the mass is at most $10p_i$ where $p_i$ is the first reading. The first selected reading is therefore $\beta\lambda^2 p_i(1+O_d(\epsilon))>0$ at the next step. Normalize the reconstructed matrix by $J_i=H_i/p_i$. With
$$
 L_i=\begin{pmatrix}I&0\\\tau T_i&zI\end{pmatrix},
 \qquad B_i=(-U_i,\ I),
$$
(10) and the marked transformation $\tau(s)L_i^{-1}$ give
$$
      J_i=L_iJ_{i+1}L_i^*+O_d(\epsilon),\qquad B_iL_i=zB_{i+1}.
$$
The $J_i$ are bounded. Products from $i$ through $j-1$ have lower blocks $U_i-z^{j-i}U_j,z^{j-i}I$ and are uniformly bounded. Left multiplication by $B_i$ and iteration give $B_0J_0=O_d(\epsilon)$, the errors summing as $\sum_{l\ge0}\lambda^l$. Hermitian symmetry gives $J_{22}=U_0J_{11}U_0^*+O_d(\epsilon)$ at the start. The diagonal traces are $1+O_d(\epsilon)$ and $p(y)/p(x)+O_d(\epsilon)$. This proves (9) on twinned pairs, including the zero-mass case by the preliminary estimate.

For arbitrary pairs apply the [scalar column with duplicates](2026-12-26-three-sharp.md#getting-scalar-copies-from-two-noncommuting-rotations) to both. It uses three levels of the two-level column, except that initial exponent 5 stops at two levels and 7 at four. Mixed endpoint words can be permuted and the two constant endpoint exponents recur as $12=5+7$, $24=7+5+6+6$. Each indexed pair therefore has a disjoint identical twin. The original ratio $r$ is unchanged at every index. Each family's mass differs from its original by $O_d(\epsilon m)$ by the fixed circuit estimates. Sum the twinned bounds, obtaining (9) without any division by a possibly vanishing individual reading. This completes (2) and (3) via (8).

## A single logarithm for the whole distribution

We prove (4) from (2), (3) and the operated test. The argument uses no matrix probes. The key is to charge an error in the distribution of a whole tail **only in proportion to the part being added to it**.

Use the original Born probabilities $q_i$ as sizes. They sum to one and a split preserves the sum on the descendants. Put $Q=\max q_i$, $\rho=|\tau a|^2\in(0,1)$, and $L=\lceil\log_{1/\rho} n\rceil$. We may assume $\delta L$ sufficiently small. A designated split has one daughter of size $\rho$ times the parent, and the other two sizes are fixed positive multiples of the parent. We will follow that daughter. We use two consequences throughout.

* If an operated split has size at most a fixed multiple of a spectator's size, that spectator changes by at most $O_d(\delta)$ **relative to itself**. Indeed (3) bounds the operated reading by a fixed multiple of the spectator's, using the reverse inequality in (3) when the operated size is larger but comparable. Apply (2). This includes zero readings.
* Along any chain of $O(L)$ simultaneously present entries of successively comparable sizes, the densities $p/q$ agree within factors $1+O_d(\delta L)$ by (3). The constants in comparability here and below depend only on the gate. If one density is zero all in the chain vanish.

Partition the original entries into bins
$$
       Q\rho^{k+1}<q_i\le Q\rho^k,\qquad 0\le k<2L.
$$
The remaining tail $T$ has sizes at most $Q\rho^{2L}$ and Born mass at most $1/n$. Process the nonempty bins from largest $k$ to smallest, thus going from small entries to large. The following deterministic choices suffice.

* At bin $k$, follow the chosen daughter of one original occurrence for $k'-k$ splits. Here $k'$ is the previously processed bin index, using $3L$ for the first stage. Keep all side outputs. The total number of splits is $3L$ by telescoping.
* After this stage there is a simultaneous chain within a fixed factor of every scale from bin $k$ through $3L$. Moving by the factor $\rho$ advances one bin. Although the intermediate chosen daughters are consumed, we keep one retained side daughter for each split at parent bin $t$, of size between $c_0 Q\rho^{t+1}$ and $Q\rho^t$ for fixed $c_0>0$, and the bottom daughter at $3L$. These representatives are never used again. Every processed descendant is within a fixed factor of this chain or of its top.

For a subset $A$ of original indices write $q(A)=\sum_{i\in A}q_i$ and $p(A)$ for the **current** sum on their descendants. For the proof keep a probability vector on the original indices. On unprocessed bins keep the actual readings. On the completed suffix $B$, initially $T$, keep only its current total and assign $p(B)q_i/q(B)$ to its indices. Omit an empty suffix. We estimate the path length of this vector in $\ell^1$.

During the stage for bin $A$, leave $A$ outside $B$ until all its splits are done. Track each original index in $A$ by summing its descendants. Every spectator in $A$ and the unprocessed larger bins has size at least a fixed multiple of the current splitting size. This holds also for previous side daughters in this stage. Thus the total absolute change of these tracked masses per split is $O_d(\delta)$ by the first consequence and the single operated test, since the readings sum to one. Normalization gives the same bound for the change of $p(B)$. Redistributing that scalar in fixed proportions costs just its absolute change. All physical steps together cost $O_d(\delta L)$.

At the end of a stage merge $A$ into $B$ in the bookkeeping vector. Put $f=p(A)/q(A)$ at this time. All descendants of $A$ have densities $f(1+O_d(\delta L))$ by the chain and averaging. Hence replacing their grouped readings by $f q_i$ on $A$ costs $O_d(\delta L)p(A)$. All entries in $B$ of size at least the bottom daughter's size $t$ likewise have density $f(1+O_d(\delta L))$. All smaller ones are original tail entries or side outputs within a fixed factor of the chain. There are at most $n+6L$ entries altogether. For each size $u<t$, (3) with the bottom daughter gives a reading
$$
                    f u(1+O_d(\delta L))+O_d(\delta f t).
$$
Since $t\le Q\rho^{3L}$, $(n+6L)t\le C Q\rho^{2L}\le C q(A)$. Therefore
$$
       |p(B)-f q(B)|\le C_d\delta L f q(B)+C_d\delta p(A).         \tag{12}
$$
For two groups already proportional internally, the exact $\ell^1$ cost of merging is
$$
        2\frac{q(A)}{q(A)+q(B)}\,|p(B)-f q(B)|.
$$
This follows by subtracting the old and new totals on $A$ and doubling. By (12) the cost is $O_d(\delta L)p(A)$. The sum of the $p(A)$ at their respective merge times is bounded, since each original mass starts unprocessed and the summed changes before its merge were already bounded by $O_d(\delta L)$ in total. Thus all merges together cost $O_d(\delta L)$. At the end the bookkeeping vector is exactly $q$.

It remains to undo the initial replacement inside $T$. It preserved $p(T)$, so the path bound gives $|p_{\rm initial}(T)-q(T)|=O_d(\delta L)$. When $\delta\ge1/n$, even twice the initial mass of $T$ is $O_d(\delta L)$. For $\delta<1/n$, if $T$ is nonempty take an original entry of largest size in $T$. Its reading $v$ is $O_d(1/n)$ by (3) against the original maximum-size entry. Comparing all of $T$ against this anchor by (3) costs $O_d(n\delta v)$ in $\ell^1$ to put it at the anchor density, and at most the same again to restore the total. This is $O_d(\delta)$. We have proved (4). $\square$

## Sharpness and what is lost

The [power rule](relative.md#size-of-a-list-and-sharpness) uses normalized $|x|^{2(1+t)}$ with $t=\delta/\log 6$. For one gate the ratio of new to old unnormalized block totals is between $3^{-t}$ and $2^t$ by the preserved squared norm and convexity. The same interval contains the ratios for a union of parallel blocks and for the whole normalization. Dividing gives (1), even with individual comparisons. On one entry $\lceil\sqrt{2(n-1)}\rceil e_1$ and $n-1$ copies of $e_1$, the large entry has Born odds between 2 and 6, multiplied by at least $n^t$ under this rule. The probability increase is $\gg\min(1,\delta\log n)$. This also explains why there is no small uniform bound over unbounded descendant lengths. From any start follow one daughter deep enough to make its Born mass arbitrarily small and then refine all other entries through many full generations. For $t>0$ their power weights tend to zero in sum, since their maximum size tends to zero and their squared sizes have fixed sum.

There is a stronger failure of individual comparisons than loss of positivity. Fix $0<\delta<1/2$ and put $\alpha=1-e^{-\delta/2}$. On lists with one label of Born probability at least $1-\alpha$ and a nonempty positive Born tail, give that tail **any fixed total** $u\in[0,\alpha]$, distributed in Born proportions, and give the dominant label $1-u$. Else use Born. The dominant occurrence is unique. If it is untouched at either endpoint it persists, and the operated group is scaled by the same factor at both ends. If an endpoint is modified and the dominant occurrence is operated, the common Born mass of the operated group is at least $1-\alpha$. Both measured totals lie in $[1-\alpha,1]$, including when one endpoint uses Born. This verifies even arbitrary parallel combined totals. With $u=0$ this is the mechanism of the [zero example](relative-aggregate.md#a-zero-reading-is-possible). With $u=\alpha$ a strictly positive law can give an arbitrarily small positive Born tail mass of order $\delta$.

In particular take $(Ne_1,e_1)$ and split the first label by the designated split. For all sufficiently large $N$ the initial list is modified, while the final list is unmodified because the largest daughter fraction is $\theta^{-2}<1/2$. The spectator changes from $u$ to $1/(N^2+1)$. With $u=\alpha$, the additive orders in (2) and (3) are attained even as $r\to0$. With $u=0$ even preservation of a zero spectator fails. Where $r\ge 2C_d\delta$, (3) does give a log odds error at most $2C_d\delta/r$ provided $p(x)>0$. There is no uniform multiplicative replacement on all scales.

Equal simultaneous labels remain substantive in the history model. Without them a single marked wire can carry all mass, moving to the first nonzero output whenever consumed. This obeys the combined test exactly and commutes on disjoint operations. We have used the extra split in (1), in particular for skew symmetry. Whether the **single operated block alone** suffices for this specific arithmetic gate is a separate question.

## Audit of the stronger hypothesis

For clarity, the original [relative theorem](relative.md#the-experiment-and-the-bounds) also holds as stated. Here is a short independent completion of its small-probability argument. Its two comparisons imply (1) at tolerance $2\delta$ by performing the two disjoint gates sequentially. Apply (3) at that tolerance. A split daughter reads its fixed Born fraction times the parent's reading within $1+O_d(\delta)$, including in histories without initial twins. Indeed its three nonzero daughters have mutually comparable fixed sizes, so (3) gives their proportions to relative error $O_d(\delta)$ whenever their total is positive, and the operated test compares that total to the parent. Zero mass propagates.

For two nonzero labels split the larger repeatedly along the daughter of squared fraction $\rho$ until the ratio of smaller to larger squared size lies in $(\rho,1]$. This costs $O(1+|\log r|)$ steps. At the end either both readings vanish or they have the Born ratio within factors $e^{\pm O_d(\delta)}$ by (3). Under the individual spectator hypothesis the untouched reading and the tracked daughter preserve their respective zero or positive status throughout. Thus comparing with a positive entry gives positivity of every nonzero occurrence. Multiplication of the step estimates gives
$$
         \left|\log\frac{p(y)}{p(x)}-\log r\right|
                          \le C_d\delta(1+|\log r|).
$$
This recovers the original conclusion without the preliminary binary multiplication argument. In that argument itself, the denominator estimate is valid because the first branch can be completed entirely before touching the second input, and is then an individual spectator. The invariant lower ratio follows from $(2r'-1-.01(1+r'))/1.01\ge7/4$ for square-root ratios $r'\ge7/4$. Clearing denominators only affects a finite terminal comparison for each fixed pair. Its constant need not be uniform in the labels. The repeated-remainder method above avoids that dependence altogether.

As another check, scale the measured weights to agree with a maximal Born entry. With $\eta=C_d\delta<1$ the log estimate bounds their summed absolute displacement by $e^\eta\sum_i q_i^{1-\eta}-1\le e^\eta n^\eta-1$. Normalization at most doubles it in $\ell^1$. This gives the same sharp order as (4) by a shorter route available under the stronger comparisons.
