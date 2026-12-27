# The leading Schmidt probability costs linear score loss

Jason Gray and Nick Etz · Jason Gray mathematics programme · proof development with OpenAI Codex

## Answer for the fixed game

For the [fixed finite game](../../obstructions-and-realization/separable/one-game.tex#L943)
let $v$ be the tensor supremum and $a(r)$ the maximum with both local
dimensions at most $r$. Write $g(r)=v-a(r)$ and $\delta=v-s$ for
the loss of a spatial strategy of score $s$. Let $p_1\ge p_2\ge\cdots$
be the eigenvalues of **either** reduced state of a normal strategy,
with zeros appended as needed. For a pure strategy these are the
Schmidt probabilities. Write $M_d=\sum_{i\le d}p_i$.

**Theorem.** There is a constant $C$ of this one game such that

$$
                         p_1\le C\delta .
$$

This answers the [leading-weight question](../../../agora/threads/how-large-can-the-leading-schmidt-probability-be-in-near-o-993618d0/README.md).
The order is sharp. More generally, the best constants
$K_d=\sup M_d/\delta$ are finite and obey

$$
 \frac{1}{g(d)}\ \le\ K_d\
 \le \frac{2A}{\displaystyle\inf_{r\ge d}
                         \sqrt{r/d}\,g(16r)} .                 \tag{1}
$$

Here and below ranks are integers. $A$ is the uniform constant
in the paired cutoff argument. Thus $K_d\to\infty$ but
$K_d=o(L(d))$ for **every** unbounded nondecreasing computable
positive integer function $L$. This estimate holds as a function
of rank alone, uniformly over all score losses. Each $K_d$ is
also the exact limiting slope as the allowed loss tends to zero.

The same method gives a [transition at Rényi order one](#the-entropy-transition).
Above one the minimum entropy is logarithmic in inverse loss with
an exact leading coefficient. At or below one, at loss $2^{-k}$,
it eventually exceeds every computable function of $k$.

## Pay for the actual rank

First take a pure strategy. For every real $t>0$ put
$N(t)=\#\{i:p_i\ge t\}$ and $W(t)=\sum_{p_i\ge t}p_i$. Whenever
$N(t)>0$ we have

$$
                      W(t)g(N(t/4))\le A\delta.              \tag{2}
$$

Here is the rank detail in the
[paired cutoff proof](https://github.com/Jason1649/Math/blob/7e04d49adc91645928626bf8caa1b6a45bed2849/research/arithmetic-to-physics/quantum-readout/One-Game-and-a-Detector.tex#L4835).
Set $b=\sqrt t/2$. Split each Schmidt amplitude $x$ into the two
amplitudes $x\sin\theta(x)$ and $x\cos\theta(x)$, with $\theta$
zero up to $b$, equal to $\pi/2$ from $2b$ onward and affine in
$\log x$ between them. Sum the two unnormalized vector states.
Total trace and all diagonal terms are unchanged. The omitted
coefficient of a cross term is bounded by

$$
 xy(1-\cos(\theta(x)-\theta(y)))
 \le \frac{\pi^2}{8\log^2 2}(x-y)^2,
$$

since $\sqrt{xy}|\log(x/y)|\le |x-y|$ for positive $x,y$.
The [linear disagreement penalty](../../obstructions-and-realization/separable/one-game.tex#L943)
bounds the squared Hilbert–Schmidt commutators with the Schmidt
matrix by a constant times $\delta$ on each side. Cauchy–Schwarz
therefore bounds the change in each joint probability by a
constant times $\delta$, independently of $t$. This works for
countable Schmidt lists. Thus the weighted sum of the two new
losses is at most $A\delta$.

The first branch weighs at least $W(t)$. Its support consists of
the indices $p_i>t/4$. Compressing both players' measurements to
the Schmidt supports gives valid effects in dimensions at most
$N(t/4)$. The other branch has nonnegative loss. This proves (2).
Replacing the actual rank by $4/t$ here would discard the information
we need.

## Choose the scale once

Set $u=M_d/(2d)$ and for $j=0,1,\ldots$ write

$$
 t_j=u4^{-j}, \qquad R_j=\max\{d,N(t_j)\}.
$$

At most $du=M_d/2$ of the first $d$ probabilities can lie below
$t_j$. Consequently
$W(t_j)\ge M_d/2$ and $W(t_j)\ge t_j N(t_j)$, giving
$W(t_j)\ge t_jR_j$. Choose $j$ maximizing $R_j/16^j$. Such a
maximum exists because $N(t_j)\le 1/t_j$. Comparison with index
zero and with the next index gives, for $r=R_j$,

$$
                     r\ge d16^j,\qquad R_{j+1}\le16r .
$$

Apply (2) **once** at this scale. Monotonicity of $g$ gives

$$
 A\delta\ge W(t_j)g(N(t_{j+1}))
 \ge \frac{M_d}{2}\frac{r}{d4^j}g(16r)
 \ge \frac{M_d}{2}\sqrt{r/d}\,g(16r).
$$

This proves the upper bound in (1) for pure states. The sum of
the first $d$ eigenvalues is a supremum over local projections
of rank at most $d$, hence convex. Apply the uniform bound to
each pure component of a mixed strategy and average the losses.
The lower bound follows by playing a maximizing size-$d$ strategy.
Such a strategy can be pure by linearity in the joint state.

For the leading probability alone it suffices to have
$g(m)\ge c/\sqrt m$. Then $K_1\le 8A/c$. More generally, in any
game with (2) and $g(m)\ge c m^{-\alpha}$, $0<\alpha<1$, maximize
$R_j/\lambda^j$ for an integer $\lambda\ge 4^{1/(1-\alpha)}$.
Now $(r/d)^{1-\alpha}\ge4^j$, giving
$M_d\le (2A\lambda^\alpha/c)d^\alpha\delta$.

## The growth of the optimal constants

For this game every $g(m)>0$ and the
[late payments lemma](https://github.com/Jason1649/Math/blob/7e04d49adc91645928626bf8caa1b6a45bed2849/research/arithmetic-to-physics/quantum-readout/One-Game-and-a-Detector.tex#L466)
gives $g(F(k))>2^{-k}$ eventually for every total computable
positive integer $F$. To handle the infimum over all $r\ge d$
in (1), take the slower function

$$
              B(r)=\min_{1\le m\le r} L(m)\sqrt{r/m}.
$$

It is nondecreasing and unbounded. Indeed all sufficiently late
$m$ already have large $L(m)$, and every fixed earlier term tends
to infinity. Also $B(r)/B(d)\le\sqrt{r/d}$ when $r\ge d$.
Search for the first $n(k)$ with $B(n(k))\ge 4^{k+1}$.
This search is computable by squaring. For
$4^k\le B(r)<4^{k+1}$ we have $r<n(k)$. Applying late payments
to $F(k)=16n(k)$ gives

$$
                    B(r)g(16r)>2^k
$$

for all large $k$. Hence the infimum in (1) is positive for every
$d$, and its product with $B(d)$ tends to infinity as $d\to\infty$.
Use $B(d)\le L(d)$ to conclude. The divergence of $K_d$ follows
from $a(d)\uparrow v$.

## Compact observables

Suppose $h_i$ is a nonnegative nonincreasing computable sequence
tending to zero. There is a game- and sequence-dependent constant
$C_h$ with

$$
                \sum_i h_i p_i\le C_h\delta.                 \tag{3}
$$

This covers the best expectation of a positive compact local
observable with this eigenvalue list, optimizing the basis.
For a proof, computably choose strictly increasing $n_j$,
$j\ge1$, with $h_{n_j}<4^{-j}$. Use the preceding result with
$L(i)=1+\sum_{n_j\le i}2^j$. By nonnegative summation,

$$
 \sum_i h_i p_i
 = \sum_i (h_i-h_{i+1})M_i
 \le \delta\left(\sup_i K_i/L(i)\right)
             \left(h_1+\sum_{j\ge1} 2^j h_{n_j}\right).
$$

More generally any computable decreasing null majorant suffices.
Some decay hypothesis beyond compactness is necessary. Choose
strictly increasing $d_j$ with $g(d_j)<4^{-j}$ and set $h_i=2^{-j}$
on $d_{j-1}<i\le d_j$ with $d_0=0$. A maximizing size-$d_j$
strategy gives a ratio in (3) exceeding $2^j$.

## The entropy transition

For $1<q\le\infty$ put $T_q=\sup \|\rho_A\|_q/\delta$, with
the Schatten norm and $T_\infty=K_1$. These constants are finite
and positive. Indeed $p_i\le M_i/i\le K_i\delta/i$. Choose rational
$0<\alpha<1-1/q$ and apply the growth result to
$L(i)=\lceil i^\alpha\rceil$. For finite $q$ this yields

$$
              \sum_i p_i^q\le C_\alpha^q\delta^q
                              \sum_i i^{-q(1-\alpha)}.
$$

Here is the exact sharpness argument. Let $J$ be $M_d$, the
quantity in (3), or any of these norms, and put $T=\sup J/\delta$.
Convexity and approximation by normalized Schmidt truncations
show that the same supremum is obtained over finite pure
strategies. In fact the scores converge, each of these functionals
is continuous in trace norm, and each fixed strategy has positive
loss. For (3) use the nonnegative sum of the Ky Fan functionals
with summable coefficients.

Take a fixed finite pure strategy of loss $\delta_0$ and play it
with weight $w=(\varepsilon-\eta)/(\delta_0-\eta)$ in a pure
orthogonally flagged direct sum with a finite strategy of loss
$\eta<\varepsilon^2$, where $0<\varepsilon<\min(1,\delta_0)$.
Block measurements give loss exactly $\varepsilon$ and the
marginal is block diagonal. Thus $J\ge wJ_0$ and
$w/\varepsilon\to1/\delta_0$. Taking the supremum over fixed
strategies, and using the definition of $T$ for the reverse
inequality, gives

$$
        \sup_{\delta\le\varepsilon}J=(T+o(1))\varepsilon .
$$

The conclusion holds already with finite pure strategies and
also for all normal spatial strategies. The two sides have
the same constants because pure states have the same positive
Schmidt spectrum on both sides.

In natural units, for every **fixed** $1<q\le\infty$ this proves

$$
 \inf_{\delta\le\varepsilon} H_q(\rho_A)
 =\frac{q}{q-1}\big(\log(1/\varepsilon)-\log T_q\big)+o(1),
$$

with coefficient one for $q=\infty$. For $0<q\le1$, monotonicity
gives $H_q\ge H_1$. The
[entropy of formation bound](https://github.com/Jason1649/Math/blob/7e04d49adc91645928626bf8caa1b6a45bed2849/research/arithmetic-to-physics/quantum-readout/One-Game-and-a-Detector.tex#L4625)
and concavity of marginal entropy give the claimed growth beyond
every computable schedule in $k$ at $\varepsilon=2^{-k}$.
The transition concerns the minimum over strategies. A particular
strategy may have much larger entropy.

The constants above are variational. The proof does not evaluate
$K_1$ numerically or give a computable modulus for its limiting slope.
