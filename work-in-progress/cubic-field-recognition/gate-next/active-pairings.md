# Two marked wires with unrestricted spectator changes

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Standard gate and experiment](mixed-erasures.md) · [Skew matrices for two factors](vector-extreme.md#two-disjoint-erasures-and-a-skew-matrix) · [Field norm descent](mixed-erasures.md#the-two-arithmetic-gates) · [Exact checks](check_active_pairings.py)

## A transfer condition on pairs

Use the standard gate
$$
      G(x,y)=(aSx+bRy,bSx+aRy,c(Sx-Ry)),\qquad
      a=\theta^3,\quad b=-\theta^2,\quad c=\theta^4,
      \quad \theta^3=\theta^2+1,\quad \theta>1.
$$
Here $S$ cycles the $d$ coordinates, $R$ negates the first, and all labels are vectors over $\mathcal O=\mathbb Z[\theta]$. Let $q$ denote the normalized squared norm at the nonreal embedding. Use zero padding and interchange of independent steps on histories.

At each history let $B(i,j)$ be skew on the current nonzero wires, with identical rows at equal labels and zero on the diagonal. Extend it by zero at any zero label. A gate with input block $A$ and output block $C$ must satisfy
$$
              \sum_{i\in A}B_{\rm before}(i,j)
                    =\sum_{i\in C} B_{\rm after}(i,j)                \tag{1}
$$
for each outside wire $j$. Thus there is also transfer in the second argument. There is **no equation** on a pair of outside wires. Assume the bound
$$
                        |B(i,j)|\le M_n q(i) q(j),\qquad
                        \log M_n=o(n)                                 \tag{2}
$$
at histories of length $n$, with $M_n\ge1$. One may replace $M_n$ by its nondecreasing majorant $\max_{k\le n} M_k$, which is still subexponential.

**Theorem.** In dimension one $B=0$. In every dimension $B(i,j)=0$ whenever the corresponding labels are $x$ and $sP x$ for $s\in\mathcal O$ and $P\in\Gamma=\langle S,R\rangle$.

In particular in dimension one there is no counterexample to the one-total Born law of the form $p(i)=q(i)+\sum_j B(i,j)$ under (1) and (2). Indeed skew symmetry gives normalization and cancels the internal terms of any operated block, so (1) gives the single operated totals. Conversely any real matrix family with some nonzero row sum satisfying (1) and (2) with $M_n=M$ constant would give a counterexample after multiplying by a sufficiently small real constant, since the absolute row sum is then at most $M q(i)$. The theorem does not assume a spectator multiplier for $B$ or a bound on the number of disjoint differences. The existence of such a representation for an arbitrary one-total law is a separate question.

In fact the direct candidate $B(i,j)=p(i)q(j)-q(i)p(j)$ always has the desired row sums, but its left side minus its right side in (1) is $q(A)\big(p_{\rm after}(j)-p_{\rm before}(j)\big)$. A representation in the unrestricted problem would need to account for this discrepancy.

## Synchronizing the two paths

Write $b(i,j)=B(i,j)/(q(i)q(j))$ on distinct nonzero wires. Split either marked wire by a unary gate and carry its mark to a child chosen with the Born fractions $\theta^{-l}$ for exponents $l=2,3,4$. By (1) the conditional mean of the new $b$ is its old value. This holds with the other wire fixed and for every adaptive choice of the two slots. In particular after a bounded number of such choices, stopped by a rule depending on the observed children, the mean of the terminal $b$ is the initial value.

Start from marked labels $x,y$. We can stop with the two marks at
$$
               \theta^n P x,\qquad \theta^{n+k}Qy                     \tag{3}
$$
for prescribed $P,Q\in\Gamma$ and integer $k$, allowing the common level $n$ to be random. Use fair independent slot choices. Subtract $k$ from the second exponent to compare levels, and advance the lower level until the gap is at most three. Now take a trial by advancing each path to the first time its adjusted level is at least $L$ beyond the current maximum, for one fixed large $L$. By [unary reachability](vector-extreme.md#a-product-of-disjoint-differences), from each of the finitely many rotations and offsets there is a word reaching exactly that target with its prescribed final rotation. Every such word has positive probability and all its strict prefixes stop short. Thus the probability of exact success has a uniform positive lower bound. On failure the gap is again at most three. The trials succeed almost surely. One can add a final prescribed split on one path with one prescribed child. Count a different child as failure and close the bounded gap again before the next trial.

Whenever success forces zero pairing, the initial pairing is zero. Indeed truncate after $r$ trials. At most $C_0+C_1r$ gates have been performed, since a step increases the level by at least two, and the initial gap and all later gaps are bounded. If the initial length is $n$ and the probability of success at each trial is at least $\epsilon>0$, the initial absolute normalized pairing is at most
$$
                   (1-\epsilon)^r M_{n+C_0+C_1r},
$$
which tends to zero by (2).

If $y$ is in the orbit of $x$ under signed powers and $\Gamma$, choose the two targets equal. Success gives zero pairing by equality and skew symmetry. This proves the assertion for that orbit, at every history.

## Using a sibling in a mixed gate

Induct on the absolute field norm of $s\ne0$. At norm one $s$ is a signed power of $\theta$ by the [arithmetic calculation](mixed-erasures.md#the-two-arithmetic-gates). For larger norm, the second gate in that calculation supplies a signed power $w$ such that all nonzero coefficients
$$
                       as+bw,\qquad bs+aw,\qquad c(s-w)
$$
have strictly smaller absolute norm. Undoing the normalization of $s$ by a signed power simply changes $w$ by the same power.

Start the two marks on $sP x,x$. Synchronize by (3) so the first marked label is $S^{-1}\theta^n s x$, and a final split of the second mark supplies **a sibling** $R^{-1}\theta^n w x$ while its own mark is on a different child. Indeed for a prescribed sibling of exponent $l$ its parent is the inverse child rotation times that sibling scaled by $\theta^{-l}$. This is exactly an allowed second target. The remaining marked child is in the signed power and rotation orbit of $x$.

The sibling pairs to zero with this second mark. Operate on the first mark together with the sibling, against the second mark. Every output pairs to zero with the second mark by induction, since its coefficient differs from one of the three smaller coefficients by a unit and a rotation relative to the mark. Equation (1) therefore gives zero for the pairing on success, before this mixed gate. Truncating the trials as above proves the induction.

## Divisibility by feedback on the latest two outputs

For $d=1$ the first and third outputs on a pair form
$$
                     A=\begin{pmatrix} a&-b\\ c&c\end{pmatrix}.
$$
This matrix has determinant $c(a+b)=c$, a unit. Fix any $0\ne t\in\mathcal O$. Modulo $t$ the group of invertible two-by-two matrices is finite, so some positive power $A^m$ is the identity modulo $t$. In particular $h=(A^m)_{21}$ is divisible by $t$ and is **nonzero** since every entry of $A$ is strictly positive at the real place.

From any marked label $u$, start the pair at $(u,0)$, use its first and third outputs as the next pair, and repeat for $m$ gates against the same outside marker. In each earlier step set aside the second output, evaluating its pairing at that very step. At the last step keep all three. The sum of the pairings so obtained equals the starting pairing, by (1) successively, and the Born weights also add correctly. All terms are integral multiples of $u$. In particular the last third output is $hu$ with positive Born fraction $\rho=|\tau h|^2$ independent of $u$. There is no requirement that a pairing set aside at one step should persist at later steps.

For an arbitrary pair of nonzero labels $u,v$, write $u=(s/t)v$ with $s,t\in\mathcal O$. The designated output $hu$ pairs to zero with $v$ by the integral case. Expand each remaining nonzero term separately by the same procedure on its own history. Every failed multiplier is integral, so any later designated multiplier still makes the ratio to $v$ integral. After $r$ rounds the terms left have total Born weight at most $(1-\rho)^r q(u)$. By (2) their pairings with $v$ sum in absolute value to at most $M_{n+mr} q(v)(1-\rho)^r q(u)$ at initial length $n$. Letting $r$ grow proves the theorem. $\square$

## Exact scalar shears using only the latest two outputs

The divisibility argument only requires one nonzero multiple of $t$. In fact **every** prescribed scalar $t\in\mathcal O$ can be made from $x$ as $t x$ up to a common signed power of $\theta$, using only one or two of the latest outputs at each step. This construction also works when the operated weights are only known to be zero on the current inputs. By nonnegativity every latest output then has weight zero, even if all the older readings are free to change.

Let $J$ interchange the two positions, and write
$$
          D_0=A,\qquad D_1=\begin{pmatrix}b&-a\\c&c\end{pmatrix},
          \qquad D_2=D_0J,\qquad D_3=D_1J.
$$
These keep either the first and third or the second and third outputs, allowing either order of the inputs. Put $W(h)=J D_{h_1} D_{h_2} D_{h_3} D_{h_4}$ for four digits $h$, so the rightmost digit acts first. The following are [identities of matrices over the order](check_active_pairings.py). Here $u$ is given in the basis $1,\theta,\theta^2$.
$$
          W(h)W(k)=\theta^{16}
                    \begin{pmatrix}1&0\\u&\epsilon\end{pmatrix}.
$$

| $h$ | $k$ | $u$ | $\epsilon$ |
|---|---|---|---|
| 0013 | 0112 | $(-2,-2,3)$ | $1$ |
| 0013 | 1112 | $(-3,3,0)$ | $1$ |
| 1013 | 0112 | $(-1,-2,2)$ | $1$ |
| 0013 | 3112 | $(-4,4,-1)$ | $-1$ |

In the ratio of the second entry to the first, the first three operations are translations and the fourth is a reflection. Conjugating by the reflection supplies the inverse translations. The three translation vectors have absolute determinant three and lie in the kernel of the surjection $\mathcal O\to\mathbb F_3$ given by $\theta\mapsto-1$. Thus every element of the kernel is available as a translation.

For a target in this kernel start on $(x,0)$. For the other residues use one first-slot split and start on $(ax,bx)$ or $(ax,cx)$. The two starting ratios $b/a=-\theta^{-1}$ and $c/a=\theta$ map to the two nonzero residues. Translate the ratio to $t$. The first entry is still a signed unit power times $x$, giving the assertion for the second.
