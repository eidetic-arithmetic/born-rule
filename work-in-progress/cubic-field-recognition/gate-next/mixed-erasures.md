# The Born law with finite commuting counters or protected unary splits

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Experiment](matched-generations.md#experiment-and-conclusions) · [Reduction to unary gates](vector-extreme.md#what-remains-for-arbitrary-finite-counters) · [Checks](check_mixed_erasures.py)

Let $\theta>1$ satisfy $\theta^3=\theta^2+1$, let $\tau$ be a nonreal embedding of $\mathbb Q(\theta)$, and set
$$
  a=\theta^3,\qquad b=-\theta^2,\qquad c=\theta^4.
$$
On vectors in $\mathbb Z[\theta]^d$ use the gate
$$
 G(x,y)=(aSx+bRy,\ bSx+aRy,\ c(Sx-Ry)),
$$
where $S$ cycles the coordinates and $R$ negates the first. Write $|x|=\|\tau x\|$ and $q(x)=|x|^2/N$ with $N>0$ the initial squared norm sum. The gate preserves this sum. Use the [history conventions](causal-histories.md#experiment-and-result) including free zeros, simultaneous equality and interchange of independent gates. Require conservation of the total on the inputs of **one** gate. Write $f=p-q$ for the deviation of the probabilities and $T_g$ for performing $g$ on the other wires. A unary gate uses one nonzero input, in either slot.

## A finite number of unary gates suffices

**Theorem.** Suppose that for some $m\ge 0$ at every history and on every family $J$ of $m$ disjoint unary gates, each surviving wire $i$ satisfies
$$
                       T_J f(i)=0.
                       \tag{1}
$$
Then $p=q$ throughout. There is no extra test on mixed gates.

Consequently any finite product of disjoint differences
$$
             \prod_{j=1}^r(T_{g_j}-z_j(t(g_j)))f(i)=0
$$
suffices, with **arbitrary** complex multipliers depending on which slots are occupied, including zeros on both unary types. The same holds for a product imposed on $p$, by adjoining one ordinary difference. Indeed the [reduction](vector-extreme.md#what-remains-for-arbitrary-finite-counters) gives (1). This covers [all fixed finite-dimensional commuting updates](disjoint-total.md#scalar-labels-and-finite-counters-with-transient-states) for the three gate types, even when the initial state and final linear functional vary from cube to cube. In particular the [two-erasure skew matrices](vector-extreme.md#two-disjoint-erasures-and-a-skew-matrix) must vanish for every mixed multiplier. The [unary counterexample](vector-extreme.md#the-obstruction-for-unary-continuations-alone) cannot extend to mixed gates.

The main step concerns signed readings $u$ on the descendants of any one list, with no normalization. Assume simultaneous equality, zero on zeros, conservation of single operated totals and $u(i)\ge-q(i)$ throughout. Here $N$ can be any fixed positive constant. Suppose each unary gate leaves every spectator with reading zero. We show
$$
                         u(i)\ge0 \qquad\text{everywhere}.
                         \tag{2}
$$
The mixed gates in the proof always act on descendants of a single chosen wire.

**How (2) gives the theorem.** If $m>0$, reserve $m-1$ unary gates $J$ and take $u=T_J f$ on the other wires and their continuations. Interchange makes the signed hypotheses valid, with erasure by (1). Thus $T_J f(i)\ge0$. Add a unary gate on $i$ to the reserved family and perform all $m$ gates. The remaining spectators have zero deviation. Each output block has nonnegative total deviation by doing its own gate last and applying the same argument with the other $m-1$ gates reserved. Normalization forces every block total to vanish, giving $T_J f(i)=0$. Descend to $m=0$.

## A zero reading to spend on a mixed gate

Call a label eligible if some coordinate is zero or all coordinates are equal up to signs. First, $u$ is nonnegative at eligible labels by the [unary sibling argument](vector-extreme.md#a-one-sided-bound-without-a-test-on-mixed-gates). To recall the proof, rotate by unary paths to a label $y$ with $(Sy)_1=0$ or $Sy=y$. This takes bounded length in fixed dimension since $S,R$ generate all coordinate sign changes and the cycle. Split $y$ in the first slot and split $bSy$ in the second slot in the first case, in the first slot in the second case. A child equals the old $cSy$ since $b^2=c$. This child reads zero by simultaneous equality and unary erasure. Expand the initial reading along this path by the single operated identities, using side readings at birth. The zero child accounts for at least a fixed fraction of the initial Born weight. Repeat the expansion separately at every other term, all still eligible. The lower bound $u\ge-q$ now gives $u\ge0$ by geometric decay.

In all dimensions split $x$ in the first slot and split $bSx$ in the first slot again. The old
$$
                       w=cSx
$$
now has reading zero. We will mix it with one of the newest daughters. In dimension at least three choose $v=ab S^2x$. Since $ab=-\theta c$ and $-b\theta=a$, the first output of $G(w,v)$ is
$$
                 z=ac(I+R)S^2x.
$$
It has a zero coordinate. Its Born weight is
$$
               q(z)=4\theta^{-3}(1-r)q(w),\qquad
               r=\frac{|(S^2x)_1|^2}{|x|^2}.
               \tag{3}
$$
If $r\le1/5$, the multiplier exceeds one, since $\theta^3<16/5$. The same strict gain holds in a neighborhood of this range. Thus the output whose reading is nonnegative can cost **more** in Born weight than the entire old input.

### Dimension two

Instead choose $v=b^2 S^2x=c S^2x$. The rotated inputs of $G(w,v)$ are $U,RU$ with $U=cS^2x$. Generally for rotated inputs $U,DU$ where $D=R$ or $S$, both involutions in dimension two, the outputs are
$$
             A,\quad DA,\quad c(I-D)U,\qquad A=(aI+bD)U.
$$
The last label is eligible in both cases. Mix the first two in the given order. The new rotated inputs are $SA,RDA$. For $D=R$ these are related by $S$, and for $D=S$ by $R$. Thus the process alternates.

At the marked embedding $aI+bD$ has norm one, with equality only on the fixed space of $D$, since $a+b=1$ and $|a-b|^2=1-2|c|^2<1$ by losslessness on opposite rotated inputs. The step $U\mapsto S(aI+bD)U$ therefore contracts strictly in operator norm over each consecutive $R,S$ pair. Equality would require $RU=U$ and $S(SU)=SU$, impossible on a nonzero vector. Compactness of the unit sphere gives the strict norm bound. The two retained Born weights tend to zero.

At each gate discard the last output, using its nonnegative reading at birth. The original sum $u(w)+u(v)$ is bounded below by the sum on the retained pair, which is at least minus its Born mass. Hence $u(v)\ge0$ as $u(w)=0$. This holds starting at every $x$. The same two unary splits always yield such a daughter of fixed positive weight fraction $|b|^4$. Iterating on the other terms as in the eligible argument proves (2) for $d=2$. Dimension one was already eligible.

## Forcing one small coordinate

Suppose $d\ge3$ and (2) fails. Let
$$
             \alpha=\sup_{i,\,\text{histories}}\frac{-u(i)}{q(i)}>0
$$
over nonzero labels, so $\alpha\le1$. Take occurrences approaching this supremum, and pass to a subsequence on which the unit vectors $\tau x/|x|$ converge to $X$. The nonnegative quantity $u+\alpha q$ has conserved operated sums. From these occurrences one may follow any fixed sequence selecting one or two of the most recent outputs as the next inputs, using zeros freely. Any chosen final output with nonzero limiting relative norm still approaches the supremum, since its $u+\alpha q$ is bounded above by the initial $o(q(x))$.

This permits the transformations $S,R$ up to nonzero scalar, and also
$$
                  I+P,\qquad I+\tau(\theta)P,\qquad P=RS
                  \tag{4}
$$
on the limiting complex direction, whenever the output is nonzero. Indeed first arrange the direction so a first-slot split yields $a y,b y,c y$ up to common scale. Mix $a y,b y$. The second and third outputs are $ab(S+R)y$ and $c\theta^2(\theta S+R)y$. Apply $R$ by another unary split. The two alternatives give (4).

We claim a finite sequence of these operations makes one squared coordinate fraction strictly less than $1-\theta^3/4$. For $d\ge5$ the smallest fraction is already at most $1/5$. For $d=3,4$ take the embedding with positive imaginary part, conjugating everything if necessary. The unitary signed cycle $P$ has simple eigenvalues $\zeta^d=-1$. Among them $|1+\tau(\theta)\zeta|$ has a unique maximum at
$$
      \zeta=e^{-i\pi/3}\quad(d=3),\qquad
      \zeta=e^{-3i\pi/4}\quad(d=4).
$$
Indeed $\arg\tau(\theta)$ lies between $\pi/2$ and $2\pi/3$ since its real part is $(1-\theta)/2$ and its modulus $\theta^{-1/2}$. Choose coordinate signs so that the component on this eigenline is nonzero. This is possible since every coordinate of an eigenvector is nonzero, and subtracting a single sign change isolates a coordinate. Powers of $I+\tau(\theta)P$ then approach this eigenline in projective space.

For a unit eigenvector $Y$, all coordinates have modulus $1/\sqrt d$. Choose a diagonal sign matrix $D$ so the signs on the two ends of exactly two cycle edges differ, for instance by changing one coordinate sign. The components of $(I+P)DY$ have moduli $|1-\zeta|/\sqrt d$ at those two positions and $|1+\zeta|/\sqrt d$ elsewhere. The smallest squared fraction is $1/5$ for $d=3$ and $(2-\sqrt2)/8$ for $d=4$. Thus a sufficiently large **finite** power works by continuity. This proves the claim.

Rotate to put the small coordinate at the position used in (3), and denote the resulting sequence again by $x$. In the two unary splits $v$ still approaches the supremum and $u(w)=0$. Yet conservation at $G(w,v)$ gives
$$
               u(v)\ge -\alpha\big(q(v)+q(w)-q(z)\big),
$$
since $z$ is eligible. By (3) the difference $q(z)-q(w)$ exceeds a fixed positive fraction of $q(v)$ along the tail of the sequence. This contradicts the defining limit at $v$, proving (2) and the theorem. $\square$

The unrestricted single-total question still allows arbitrary dependence on disjoint gates. A counterexample must violate every finite product above, including the identities with transient states.

## Protecting spectators only under unary splits

There is a complementary way to let the apparatus remember arbitrarily many mixed operations. Here we assume protection of individual spectators under both unary splits and **no** condition on disjoint differences. Keep all the original single-total axioms.

**Theorem.** If both unary splits protect every individual spectator, the single operated totals force $p=q$ on all histories in **every vector dimension**. Mixed gates are tested only on their own operated totals.

The proof uses two mixed gates. One inserts a prescribed scalar multiple of a given vector. The other removes it. Repeating disjoint copies of these gates averages one ratio by a binomial distribution. This first proves equality of the ratios $p(x)/q(x)$ within each class under nonzero field scalars and $\Gamma=\langle S,R\rangle$, giving the scalar result. A [return argument on coordinate supports](#returns-to-smaller-coordinate-supports) then compares different classes.

### Ratios under unary splits

At a fixed history the ratios agree on labels differing by a signed power of $\theta$ and an element of $\Gamma$. Here are details needed for circuit memory. Apply [duplicate transfer](causal-histories.md#a-transfer-for-arbitrary-gates) just to the two unary gates, using the [scalar duplicate column](causal-histories.md#applying-the-transfer-to-the-three-output-gate). This realizes the current readings by a nonnegative function on all unary descendants, satisfying the unary equations.

Fix a present nonzero label $x$. For all large $k$ and all $P\in\Gamma$ the label $\theta^k P x$ occurs on a unary path, by [unary reachability](vector-extreme.md#a-product-of-disjoint-differences). On these labels the ratio is a nonnegative harmonic function of $(k,P)$. The transition chooses the slot uniformly, then a child with its Born fraction. The exponent increases by $2,3$ or $4$ and the signed rotation is multiplied on the left by a member of $\Gamma$.

To see constancy, start at any sufficiently large level $l$ in the strip of levels $l,\ldots,l+3$. Stop at first entry into the analogous strip at $l+L$. For fixed sufficiently large $L$, the hitting distribution from every state in the first strip assigns at least a common $\epsilon>0$ to **each** state in the next. Indeed use first a sufficiently long path to the desired predecessor, then an exponent-four step with the appropriate predecessor rotation. Such paths exist by the same reachability, and the transition probabilities do not depend on $l$. Harmonicity and nonnegativity now bound every value in all later strips at spacings $L$ by the initial maximum divided by $\epsilon$, since the maxima cannot increase in passing backwards and each value in the earlier strip is at least $\epsilon$ times the later maximum. More explicitly, to bound a remote strip, stop one strip before it and then take the last transition. The initial value is an average of values each at least $\epsilon$ times that remote maximum. The oscillation contracts by at least the factor $1-\epsilon$ at each backward step by the common atom. Thus each initial strip is constant, and overlapping strips give one constant throughout. Backing up unary paths proves the assertion on the original list.

We can therefore reserve arbitrarily many copies for any **finite** set of experiments on a represented class, rescaling each experiment as a whole by a sufficiently high power of $\theta$. Indeed branch first to get enough separate wires, then apply reachability on each one. Keep an untouched representative of fixed positive weight by first splitting off a spare. Unary preparation preserves all old ratios, including the ratio on the prepared class by conservation.

### A binomial comparison

Fix a reference wire $x$ and denote its current ratio by $A$. We induct on $n=|N_{K/\mathbb Q}(s)|$ for nonzero $s\in\mathbb Z[\theta]$. We prove both that $sx$ has ratio $A$ whenever present with $x$, and that a scaled copy of $sx$ can be prepared from $x$, keeping a representative of $x$ and preserving $A$. All statements allow independent unary rotations and signed unit powers. Normalize $s$ by such a power so $1\le s<\theta$ at the real embedding. The arithmetic verification below includes that the only normalized element with $n=1$ is $1$.

Write $X=sx$ and denote its ratio by $B$. For $n>1$ the [two arithmetic gates](#the-two-arithmetic-gates) below have the following properties. All labels are indicated by their coefficients on $x$ after undoing the slot rotations on the inputs by unary preparations. We call a coefficient smaller if its absolute field norm is less than $n$.

* Gate $g$ takes two smaller coefficients to $s$ and two smaller coefficients. The Born fraction on $s$ among the outputs is $p_0$.
* Gate $h$ takes $s$ and a signed power of $\theta$ to three smaller coefficients. The Born fraction on $s$ among the inputs is $r_0$, where $0<p_0<r_0<1$.

Zeros are harmless. First suppose that the required nonzero input classes are already present as well as $x,X$. Reserve disjoint copies of $N$ gates $g$ and $N+1$ gates $h$, with separate fixed spares of $x,X$. Write $A_{ij},B_{ij}$ for the two spare ratios after the first $i$ gates of the first family and the first $j$ of the second. Every smaller coefficient has ratio $A$ on its current list by induction. Interchange and the operated totals therefore give
$$
 A_{ij}=(1-p_0)A_{i+1,j}+p_0 B_{i+1,j},\qquad
 A_{i,j+1}=(1-r_0)A_{ij}+r_0 B_{ij}.
$$
Eliminating $B$ gives
$$
 A_{ij}=(1-t)A_{i+1,j}+t A_{i+1,j+1},\qquad t=p_0/r_0\in(0,1).
$$
Iterating from $(0,0)$ and $(0,1)$ expresses the two values as averages on the same final row with the $\operatorname{Bin}(N,t)$ distribution and its translate by one. Their distance in total variation is the largest atom by unimodality, hence tends to zero by Stirling's formula. All $A_{ij}$ are bounded by the reciprocal of the fixed spare weight. Consequently $A_{01}-A_{00}$ tends to zero. By the second equation this difference is the fixed number $r_0(B-A)$, since the initial unary preparations preserve the ratios. Thus $A=B$.

If smaller input classes are missing, prepare them by induction from separate copies of $x$. This preserves $A$ but might change $B$. Reserve in advance a disjoint gate $h$, possible because its second input is a signed power times $x$. If $h$ goes first, the reference ratio immediately becomes $(1-r_0)A+r_0B$ by its operated identity, and the preparations preserve that value. If the preparations go first, the preceding comparison gives equality of the ratios at their end, so $h$ leaves the reference ratio $A$. Comparing the two orders proves $A=B$ before the preparations. Finally the smaller inputs of $g$ can now be prepared from $x$ alone, and applying $g$ creates the desired scaled copy of $X$. All its outputs have the same ratio as the retained reference by the equality just proved. The operated identity shows that this ratio has been preserved. This completes the induction.

For $y=(s/t)x$ with nonzero integral $s,t$, prepare a scaled $sx$ from $x$ and a scaled $ty$ from $y$ on disjoint sets of wires. After the first preparation its output already equates the ratios on both sides by the integral assertion. The second preparation preserves that value on its own side. Comparing the two orders on the final matching classes proves equality at the start. Unary rotations give the asserted equality within each class.

### The two arithmetic gates

Use rotated scalar inputs, so the outputs of $(u,v)$ are $au+bv,bu+av,c(u-v)$. Write $D=a-b$. For signed powers $t,w$ take
$$
\begin{array}{c|c|c}
 &\text{rotated inputs}&\text{outputs}\\ \hline
g &(s+bt,s-at)&s,\ s-Dt,\ ct\\
h &(s,w)&as+bw,\ bs+aw,\ c(s-w).
\end{array}
$$
Thus the strict fraction comparison is exactly
$$
               |s-Dt|^2+|ct|^2>|w|^2.
$$

For $n\ge100$ take $t=\theta^{-4}$ and $w=1$. The comparison holds since $ct=1$ and $|s|=\sqrt{n/s}>8$ while $|Dt|<3$. The following strict upper bounds on the ratios to $s$ at the real and marked embeddings follow by $1\le s<\theta$, $1.46<\theta<1.47$ and the triangle inequality at the marked embedding. For the real ratios one can take the two endpoints of the interval $1/\theta\le1/s\le1$.

| Coefficient | Absolute real ratio | Absolute marked ratio |
|---|---:|---:|
| $s-\theta^{-2}$ | $0.69$ | $1.19$ |
| $s-\theta^{-1}$ | $0.54$ | $1.16$ |
| $s-Dt$ | $0.23$ | $1.34$ |
| $as+b$ | $1.72$ | $0.66$ |
| $bs+a$ | $1.01$ | $0.76$ |
| $c(s-1)$ | $1.48$ | $0.54$ |

In every row the real bound times the square of the marked bound is below one, as required.

For $n<100$ write $s=s_0+s_1\theta+s_2\theta^2$. Each coefficient has modulus less than $16$. Indeed interpolate at the three roots $z$ of $F(T)=T^3-T^2-1$, with basis polynomials
$$
             \frac{T^2+(z-1)T+z^2-z}{F'(z)}.
$$
All numerator coefficients have modulus at most $1.5$ since $|\tau(\theta)-1|^2=\theta+\theta^{-1}=\theta^2$ and $|\tau(\theta)^2-\tau(\theta)|=\sqrt\theta$. Each denominator exceeds $2.1$ in modulus by $F'(z)=z(3z-2)$ and $\Re\tau(\theta)=(1-\theta)/2$. The three data have moduli below $1.47,10,10$. The [integer check](check_mixed_erasures.py) enumerates this box, retaining exactly $45$ normalized elements including $1$. For each of the other $44$, the two displayed gates work with $t=\theta^i$, $-7\le i\le-1$, and $w=\theta^j$, $-1\le j\le3$, for at least one choice of the two exponents. The check compares field norms by determinants and the marked squared values by $|u|^2=|N(u)|/|\sigma u|$, where $\sigma$ is the real embedding.

### Returns to smaller coordinate supports

Call the number of nonzero coordinates of a label its support size. We induct on $k$ to show that all present nonzero labels of support size at most $k$ have one ratio, with no restriction on the other labels present. For $k=1$ this follows from the scalar comparison and rotations.

We also need to prepare classes of support size at most $k-1$ from any one wire of this range. The preparation uses only this range throughout, so the induction hypothesis and the operated totals preserve its common ratio. To get an axis from a larger support, take two unary copies, rotating their gate inputs to agree except for one sign. Their difference supplies the axis. Rotations and the scalar preparations now give any desired axis class. Combine disjoint supports by taking the third output of a gate with the second rotated input negated. To align the scales, if we have multiples $rU,sV$ of the desired parts, multiply them by $ms,mr$ respectively, with a positive integer $m$ clearing the two field denominators. This is possible by the integral preparations in the binomial comparison. Additional signed unit powers can be equalized by unary paths. This constructs every required class recursively, keeping a spare at each step. In these constructions the two rotated inputs can be prescribed up to a common scale by undoing the slot rotations on separate unary paths.

Suppose a lower-support label and a label $X$ of support size $k$ are both present. Denote the common ratio on the nonzero smaller supports by $A$. Write $X=U+V$ with $U,V$ nonzero and disjointly supported. For $i=-1,0,1$ use the six classes represented by
$$
             X_i=U+\theta^i V,\qquad Z_i=U+D\theta^i V,
             \qquad D=a-b.
$$
We keep separate names for classes that happen to coincide. Use the seven symbols $A,X_i,Z_i$ also for their current ratios. Each symbol has a prescribed operation, consuming descendants of one wire in that class, or of the lower-support wire for $A$. The following are the rotated inputs and output classes of its last gate. Set $V_i=\theta^i V$.

| Symbol | Rotated inputs | Output classes |
|---|---|---|
| $A$ | $U,V$ | $X_{-1},X_1,X_0$ |
| $X_i$ | $U+V_i,U-V_i$ | $Z_i,Z_i,A$ |
| $Z_i$ | $U+D V_i,-U+D V_i$ | $X_i,X_i,A$ |

For the first row use the smaller-support preparation. The other two require only unary preparations, since all sign changes of individual coordinates are available. In the second row the last output is $2cV_i$. In the third row the first two outputs are $D(U+V_i),-D(U-V_i)$ and the last is $2cU$.

Each current ratio is therefore an average of the indicated successor ratios **after its operation**, with strictly positive fixed probabilities given by the Born fractions of the three outputs. The preparations before that last gate preserve the selected ratio. The process on the seven symbols starting at $A$ returns there almost surely, since from every other symbol the chance of a direct return is bounded below by a positive constant.

**Why the operation counts suffice.** Start with separate sources for $A$ and $X_0$. Supply $X_{-1},X_1$ from the first $A$ operation, and $Z_i$ from the first $X_i$ operation. At each source keep a fixed spare and use further unary splits to supply an ordered sequence of disjoint inputs for its operations. For example, feed one child to the next operation and split a sibling for the following one. Fix all the scripts in advance, separately for every source and use number. Use no other wires, even when an extra copy of a class occurs. Preparatory unary splits at a newly supplied source preserve the ratios. Each source's first supply comes from a prescribed operation with fixed ancestors, so the positive weights of the seven spares do not depend on the order of the operations. All ratios read at the sources are uniformly bounded by the largest reciprocal spare weight.

At any finite stage, the history depends only on the seven counts $n$ of operations, for orders respecting the indicated supplies. Indeed the same number of uses of each source consumes the same ordered prefixes of disjoint inputs. The only dependencies between different sources are the stated first supplies. Any two orders respecting these dependencies are related by interchanges of disjoint steps. We write $A(n)$ for the current ratio of the lower-support spare. All return paths from $A$ can be appended at any such stage, since their first operation itself supplies both remaining $X_i$ sources if needed.

**Averaging on returns.** Let $C$ be the random vector of operation counts up to the first return to $A$. Iterating the average identities until that return gives
$$
                         A(n)=\mathbb E A(n+C).
$$
Indeed the remainder after truncation is bounded by the uniform spare bound times the probability of not yet having returned. The distribution of $C$ is independent of $n$. For each possible return vector $v$ we have $A(n+v)=A(n)$. To see this, iterate the equation with the lazy increment, zero with probability $1/2$ and an independent $C$ otherwise. Among $L$ increments condition on the locations with value in $\{0,v\}$ and on all the other values. The number of those locations tends to infinity in probability. On them the multiplicity of $v$ has a binomial law with fixed parameter strictly between zero and one. Translation by $v$ changes its law by vanishing total variation as above. Boundedness gives the equality.

Let $e_A,e_i,f_i$ denote the unit count vectors for $A,X_i,Z_i$. Three possible returns have counts
$$
          e_A+e_i,\qquad e_A+e_i+f_i,\qquad e_A+2e_i+f_i.
$$
Comparing the first two proves $A(n+f_i)=A(n)$ whenever the $Z_i$ source is available, by appending the first return at $n+f_i$ and the second at $n$. Comparing the last two similarly gives $A(n+e_i)=A(n)$ whenever $X_i$ is available. Now start at $X_0$ and stop upon reaching $A$. Only $X_0,Z_0$ operations occur until then. All preserve $A$ by these identities. The same bounded averaging proves $X_0=A$ initially.

Finally suppose two labels of support size $k$ are present without a smaller one. On each, separately, use the second row of the table to produce a nonzero lower-support label. After the first operation all present ratios on supports of size at most $k$ agree by the case just proved, and the operated identity identifies their value with the initial ratio on the first selected wire. The second operation preserves that common value. Reversing their order gives equality of the original two ratios. This completes the induction. Taking $k=d$ and normalizing proves the theorem. $\square$
