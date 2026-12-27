# A copy can use a singular branch for the leading term

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Local notation](partial-fitting.md#decision-on-the-unit-summands) · [Inverse paths and orbit obstructions](partial-orbits.md) · [Checks](check_partial_orbits.py)

## A finite branching test

Keep the lattice, paired gate, nonsingular hyperbolic pure return $U$ and at least one invertible mixed letter. Use the unital order $A$ of the letters. Put $S=\{p:p\mid q\det U\}$ where $q$ is the least common multiple of the absolute determinants of the invertible mixed letters. Write $A_p=\mathbb Z_p\otimes A$. At $p\in S$, $e_p\in\mathbb Z_p[U]$ projects to the unit space $E_p$ of $U$ along its contracting space. No invariance under the other letters is assumed.

Take a finite menu of finite trees. An internal node is either a unary $U$ or a binary node computing $D(y+z)$ with any mixed letter $D$. A zero child permits unary use of $D$. The word of a leaf is read starting with the root on the **left**, so the tree computes the sum of the leaf words applied to their respective inputs. In each tree designate some leaves active, each with at least one mixed step on its path. Reserve one **other** leaf with nonsingular word $B$. All undesignated leaves are zero. Active words $W_i$ can be singular.

**Test.** For every tuple $(v_p\in E_p)_{p\in S}$, some **one tree** in the menu satisfies
$$
                v_p\in\sum_{i\ {\rm active}} W_i e_p A_p v_p
                               \qquad(p\in S).                       \tag{1}
$$
Require at least one active leaf. For a fixed menu this is a finite decision by the [separate local field tests](partial-orbits.md#following-the-inverse-through-several-local-spaces).

**Theorem.** A successful test gives copies from the side branches of every singleton. Hence uniqueness is equivalent to one nonzero conserved positive semidefinite ray on every nonzero invariant rational space. A gate can pass (1) even when **every** forward path of nonsingular letters with two mixed steps is zero modulo a bad prime.

A simple case takes $W=U^a D W'$ for an invertible mixed letter $D$, with $W'$ an arbitrary forward word. If $W$ preserves every $E_p$ and acts there with unit determinant, use one active leaf for $W$ and the sibling at $D$ for the reserve. Indeed the inverse on $E_p$ is a polynomial in the restriction over $\mathbb Z_p$. For several active leaves the test permits different parts of a vector to come through different words.

## Keep one branch for the exact error

Write $I$ for the ideal of words with a mixed step. By (1), for every $v_p\in E_p$ one has $v_p\in I_p v_p$. The [basis elimination and short sum argument](partial-fitting.md#starting-with-many-mixed-steps) gives a fixed $m$ and for each $h\ge1$ an expression
$$
            U^{mh}=\sum_{j\le O(h+1)} c_j T_j,\qquad
                        |c_j|\le\exp(O(h)),
$$
with each forward word $T_j$ having length $O(h)$ and at least $h$ mixed steps. Take a nonzero lattice label $x$ and put $x'=U^{mh}x$. Choose positive integers $t,s$ each a sufficiently large constant times $h$. Constants below are uniform over choices of trees.

Apply (1) to $v_p=e_p U^s x'$. For each active child the new input at $p$ belongs to $e_p A_p v_p$. Apply (1) to its tuple in turn. Repeat to depth $h$, keeping only the reserve at the very first tree and setting all other reserves to zero for now. Every terminal input belongs to $e_p A_p x'$, since this module contains $v_p$ and is closed under $e_p A_p$.

Thus we have words $P_i$ of length $O(h)$ with at least $h$ mixed steps, and
$$
             e_p U^s x'\in\sum_i P_i e_p A_p x'.                     \tag{2}
$$
Keep **only a bounded number** of terminal leaves. For each $p$ choose generators of the module on the right from the displayed summands, using at most $\dim_{\mathbb Q} V$ elements. Indeed take a basis modulo $p$ times that module out of the given generators, then use Nakayama's lemma. Keep the union of the chosen leaves over $S$. Set the others to zero. This argument does not require a bound on the index of the module in its saturation.

On the reserve put a chain of $h$ mixed additions using a fixed invertible letter $D_*$, with both inputs available at each node. Its word down to the bottom is $P_0=B D_*^h$. Put $d=|\det P_0|$. Then $d\le\exp(O(h))$, every prime divisor lies in $S$, and $dP_0^{-1}\in A$.

At each $p$ the module $e_p A_p x'$ equals $U^t e_p A_p x'$ by the unit property. Choose $b_{ip}\in e_p A_p$ so that (2) holds with terminal inputs $U^t b_{ip} x'$. By the Chinese remainder theorem take $b_i\in A$ with $b_i\equiv b_{ip}\pmod {dA_p}$ for all $p\in S$ and $\|b_i\|\ll d$, using a fixed integral basis. For $s$ large enough, $U^s(1-e_p)\in d A_p$ by contraction on the complement. Consequently
$$
             L=U^s-\sum_i P_i U^t b_i,\qquad Lx'\in d A x'.
$$
Here we used integral lattice membership in $Ax'$, since away from $S$ the integer $d$ is a unit. In particular $P_0^{-1} Lx'\in Ax'$.

Use bars for the real algebra modulo the ideal generated by the expanding projection of $U$. There $\|\overline{U^j}\|\ll\exp(-\kappa j)$ for some $\kappa>0$. Put $C=P_0^{-1}L$. Both $C$ and the $U^t b_i$ have norm at most $\exp(O(h+s+t))$ and barred norm at most
$$
                     \exp(O(h)-\kappa\min(s,t)),
$$
where the last $O(h)$ is independent of the constants in $s,t$. The [kernel rounding argument](partial-fitting.md#rounding-in-a-moving-kernel) gives $a_0\in A$ with $a_0 x'=C x'$ and the same bounds, allowing constants depending on $x$. Explicitly, take any integral lift $a'$ of this value at $x'$. Round $U^{-t}(a'-C)$ in the kernel of evaluation at $x'$ to an integral kernel vector $b$, with error $O_x(1)\exp(O(h))$ by the minor bound there. Use $a_0=a'-U^t b$.

Putting $a_i=U^t b_i$ for the retained active leaves, we have the **exact identity**
$$
                      U^s x'=P_0 a_0 x'+\sum_i P_i a_i x'.            \tag{3}
$$
Choose the constants in $s,t$ so all $\|\overline{c_j a_i}\|\le1$, including $i=0$, and so every $T_j$ is shorter than $s$. The [forward digit lemma](2026-12-26-noncentral.md#forward-digits-in-a-matrix-algebra) then writes each $a_i x'$ as a sum of $O_x(h^2)$ signed forward words applied to $x$, all starting in time with some $T_j$.

There is a capacity issue in (3). Two terms with the same first mixed node cannot both use its two children freely. Prune the iterated tree to the bounded number of retained paths, counting the original reserve as one path up to $B$. There are now only $O(1)$ branching nodes **in total** before extending the reserve. At every mixed node with just one retained child duplicate that child's entire subtree on its unused side. If necessary exchange the original child to the left. This does not change the target sum when the old inputs are partitioned among the duplicates. Each retained active path has at least $h-O(1)$ such doublings. The reserve has its $h$ free doublings. Hence there are enough slots for each leaf's $O_x(h^2)$ terms, even using only a right child against zero at the last free doubling for each term, to choose its sign. Below that doubling the single desired path uses only forward letters with zero partners. At other nodes take sums.

For large $h$ the total number of nonzero inputs is also less than $2^h$. The [two colors at each mixed split](partial-fitting.md#paying-for-the-copy) supply disjoint occurrences from the side branches of $x$ before the pure output $U^{s+mh}x$, because every word starts with a $T_j$ in time. Thus (3) gives a second occurrence of that pure output. The [singleton criterion and cone test](partial-fitting.md#paying-for-the-copy) finish the proof. $\square$

## Opposite answers with the same number of outputs

Take the [two gates on six counters](partial-orbits.md#two-gates-on-six-integer-counters). Make a third gate by splitting $D_2$ into its two columns **instead** of splitting $D_1$. All three have the same conserved ray by orthogonality of the columns, the expanding real summand and the two off-diagonal entries of the remaining invertible mixed letter. The two split gates each have fourteen outputs.

Write $e_{ij}$ for the matrix units over $K$. In the third gate $D_1=\alpha^4(e_{12}+3e_{21})$ is the only invertible mixed letter. The new column $F=\alpha^4 e_{21}$ gives
$$
                         D_1 F=\alpha^8 e_{11}.
$$
This word preserves the unit space at the only bad prime $3$ and is a unit there. Use it as the active path with the other input at $D_1$ reserved. This proves uniqueness.

In contrast, every nonsingular forward word with at least two mixed steps vanishes modulo three. Indeed $D_1 U^j D_1$ vanishes modulo three for every $j\ge0$, because $U$ is diagonal. Thus **no** menu of nonsingular inverse paths in the [earlier copying test](partial-orbits.md#following-the-inverse-through-several-local-spaces) can work. Two successive inverse choices there would put a primitive vector of $E_3$ in three times the lattice.

Splitting $D_1$ gave [two laws distinguished on a pair](partial-orbits.md#two-gates-on-six-integer-counters). Splitting $D_2$ forces the Born law. The split keeps the quadratic equation and the number of outputs fixed, while changing which singular direction can be carried back to the unit space through the invertible mixed letter.
