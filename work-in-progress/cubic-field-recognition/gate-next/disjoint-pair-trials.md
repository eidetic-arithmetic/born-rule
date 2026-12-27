# Every pair of scalar labels can be tested independently at the limiting deficit

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Scalar gates](modular-deficits.md) · [Translation words](active-pairings.md#exact-scalar-shears-using-only-the-latest-two-outputs) · [Single-mark trials](anchored-frontiers.md) · [Checks](check_disjoint_pair_trials.py)

Use the scalar single-total experiment with free zeros, simultaneous equality and interchange of disjoint operations. At a given history let $\alpha$ be the infimum of $p/q$ over its nonzero wires and those at all its continuations. A defect gives $0\le\alpha<1$ by normalization.

**Theorem.** Fix any finite sequence of ordered scalar pairs $(u_i,v_i)$ over $\mathcal O$, excluding $(0,0)$, and any $\gamma>\alpha$. At a continuation one can reserve **disjoint** gates on inputs
$$
                         (s_i u_i,s_i v_i)
$$
with nonzero $s_i\in\mathcal O$. Perform these gates in their specified order, interspersed with finitely many other disjoint gates, all available before the first one. At each specified gate, all nonzero inputs just before it and all nonzero outputs just after it have $p/q<\gamma$. One can leave arbitrarily many unused identical copies of each tested label. All scales can be specified in advance up to **one** common nonzero integral factor, with the relative scales chosen by the construction. They need not be equal.

Thus the infimum of the maximum of the two input ratios, over simultaneous pairs at any integral scale of a specified template, is exactly $\alpha$. The claim holds for arbitrary field slopes, with both readings at a common history. In the multi-gate statement the observations are along one ordered path through a cube. Nothing is claimed about its other corners.

## Every elementary matrix from active pairs

Let $\theta^3=\theta^2+1$, $\mathcal O=\mathbb Z[\theta]$, $a=\theta^3$, $b=-\theta^2$, $c=\theta^4$, and $D=a-b$. Use $G(X,Y)=(aX-bY,bX-aY,c(X+Y))$. A matrix word acts on the latest pair only. Retain two of the three outputs at each step and allow reordering. Say a matrix is available up to scalar if a word gives a common nonzero scalar times it. The [eight-step identities](active-pairings.md#exact-scalar-shears-using-only-the-latest-two-outputs) give the lower shear $E_{21}(t)$ for $t\in(1+\theta)\mathcal O=D\mathcal O$ up to scalar.

Keep also the first two outputs. The two matrices
$$
        H=\begin{pmatrix}a&-b\\b&-a\end{pmatrix},
        \qquad A=\begin{pmatrix}a&-b\\c&c\end{pmatrix}
$$
give
$$
         H^2=DI,\qquad
         M=AH=\begin{pmatrix}D&0\\c&-c\end{pmatrix}.
$$
The inverse of $A$ is available up to scalar. In fact a translation word containing $A$ followed by its inverse translation gives a scalar identity. Rotate its factors to put that occurrence first and omit it. All the matrices are nonsingular. The inverse of $H$ is available by its square. Consequently
$$
                    M E_{21}(t) M^{-1}=E_{21}(-ct/D)
$$
gives **every** lower shear up to scalar, since $c$ is a unit. Interchange gives every upper shear. When the target matrix is integral and has a unit entry, the scalar relating the word to it belongs to $\mathcal O$.

### The division used on the two entries

For completeness, $\mathcal O$ is Euclidean for the absolute field norm. For $z=x+y\theta+w\theta^2$ the norm polynomial is
$$
        N(x,y,w)=x^3+x^2(y+w)-3xyw-2xw^2+y^3+y^2w+w^3.
$$
After translating a point into the real coordinate cube $[0,1]^3$, subtract one of the eight corners. One can make $|N|\le17/27$. The following gives the small rational certificate.

For each lower corner $i/3$ of a third-sized box, $i\in\{0,1,2\}^3$, try the eight integral corners $e\in\{0,1\}^3$. On the unit cube in variables $X$ use the polynomial $N(i-3e+X)$. Its Bernstein coefficients of degree three separately in each coordinate are found by replacing $(v+X)^j$ in that coordinate at index $k$ by
$$
            \sum_{l=0}^j {j\choose l} v^{j-l}
                         {k\choose l}/{3\choose l}.
$$
Indeed the binomial average of $\binom{k}{l}$ is $\binom{3}{l}X^l$. The [exact enumeration](check_disjoint_pair_trials.py) takes the maximum absolute coefficient over $4^3$ indices, then the minimum over the eight choices of $e$, then the maximum over the 27 boxes. The result is $17$. Positivity and partition of unity of the Bernstein basis give the bound after division by $27$. Applying it to any quotient gives strict norm descent.

For any nonzero column $(u,v)^t$ over $\mathcal O$, elementary operations and interchanges now reduce it to $(d,0)^t$, with $d$ a generator of the two-entry ideal. To construct the original column from $(x,0)^t$, first use $E_{21}(d)$ and retain only the second result, padding by a fresh zero. Then undo the reduction. Thus we obtain
$$
                             (\lambda ux,\lambda vx)                 \tag{1}
$$
for a fixed nonzero integral multiplier $\lambda$. Each step uses only the latest outputs and zeros. To see integrality also on the inverse reduction, each elementary factor separately has a unit entry. A scalar identity word can ensure the last pair is freshly produced.

## Switching to unused copies at every gate

Starting with a formal input $1$, make (1) for the first prescribed pair and perform its test gate. Choose any fixed nonzero output to be the new singleton and repeat for the next pair. This gives a finite program of coefficients, including all intermediate pairs. Record each nonzero wire when it is set aside, and record the nonzero wires of the last gate. The sum of the Born weights of the records equals that of the initial wire. The same is true for the readings at the respective recording times by the operated identities.

Before this program use the [reverse-order preparation](anchored-frontiers.md#preparing-the-list-in-reverse-order) to supply, at a common scale $x$, spare copies of **all** input and output coefficients in the formal program, with enough occurrences for every use. The preparation itself follows latest outputs. In the program proper, always operate on fresh prepared copies of the required inputs, even the first time. These have exactly the readings of the corresponding latest outputs at that moment by simultaneous equality. Consequently the two record sums still hold for the combined trial starting before preparation. The program gates now act on disjoint occurrences already present at the same history. All earlier unused copies can drift freely in the meantime.

Consider also all truncations just after any operation, recording every latest output at the end of a truncation. Each truncation has the same two sum identities. Let $\rho>0$ be the smallest positive Born fraction of a record relative to the starting wire, over all these finite choices. This number is independent of the starting label because the coefficients are fixed. Choose a starting occurrence in the specified future with
$$
                          p/q<\alpha+\rho(\gamma-\alpha).
$$
In any truncation the starting ratio is a weighted average of the record ratios, each at least $\alpha$. None can reach $\gamma$. All truncations are actual prefixes of the same program, with the full supply made before its disjoint part. This gives the strict bound on all inputs and outputs at the stated times. $\square$

## Uniform readings at every corner of a cube

The unary switches can have **three choices at the same input**. A mixed gate of arbitrary field slope can be included in a switch that performs several disjoint operations together.

**Cube theorem.** Choose any finite list of independent switches of the following kinds.

* Leave one input alone, or split it in either slot.
* Leave a pair alone, or apply a mixed gate of slope $-1$ or $c^{-1}-1$ in its specified order.
* Leave a pair of slope $b/a$ alone, or operate on it in either order.
* Leave a finite group of disjoint gates alone, or perform the whole group. The group can contain the prescribed tests of any ordered program in the first theorem.

Fix any further pair $(u,v)\ne(0,0)$ and $\gamma>\alpha$. At one history such switches are available, along with a separate gate on a scaled copy of $(u,v)$. At **every** joint choice, both nonzero readings on that pair before its gate and all nonzero readings on its outputs just after the gate have ratio below $\gamma$. The same is true if the final pair gate is replaced by the whole ordered disjoint program from the first theorem, using the same scales and order at all corners. The switch labels are chosen by the construction.

For the first kind use (1) to supply $(X,cX)$, absorbing the scale into $X$. If the switch is used in either slot, its third output is $cX$. If omitted, the compulsory preparation already gave $cX$. Continue with that label in every case. For the second kind supply $(X,sX)$ for $s=-1$ or $s=c^{-1}-1$. The optional operation has $X$ as one of its outputs, so continue with $X$ either way. For the third kind first split $X$ in the first slot. The first two children $(aX,bX)$ in either order give third output $cX$ since $a+b=1$. Bypass the switch by selecting the third child of the original split.

In general design the optional program first, from one formal input. Choose a nonzero output $\kappa$ of its last test. The compulsory preparation supplies $(X,\kappa X)$ by (1). When the program runs on copies starting at $X$, the chosen last output is $\kappa X$. When omitted use the compulsory second label. Thus even the scales of the later operations agree exactly in the two cases.

Use one preliminary supply of fresh copies for this entire program, including all switches and the prescribed final tests. Run every step on its own prepared occurrences. With any choice of switches, the record argument and its truncations apply because every next input has an equal latest output. Take the minimum positive fraction over all these finitely many possibilities before choosing the starting wire. The same occurrence therefore works for all corners. By interchange, perform all compulsory steps preceding the final tests first, regardless of their positions among the switches. This produces the one common base for the switches, and all readings in the final tests are unchanged. $\square$

In particular at any prescribed cube dimension one can make the oscillation of the ratios on a whole further pair experiment arbitrarily small while keeping its deficit bounded away from zero if $\alpha<1$. This gives no upper bound on differences at cubes with arbitrary fixed labels and arbitrary base histories.

## Making the whole list depend on a prescribed history

There is also a way to aggregate the abandoned siblings in the causal order. Suppose a history has a defect and at least one nonzero wire carries a mark. Pass the mark to every output of any operation with at least one marked input, ignoring zero outputs. In at most one more step than the number of unmarked nonzero wires one can obtain a defect with every nonzero wire marked. The defect persists at every intermediate history.

Indeed if a marked and an unmarked wire have nonzero total deviation, mix them. This reduces the unmarked count by one and leaves a defect. Otherwise all marked deviations equal one value and all unmarked deviations equal its negative. Since there is a defect, the counts are equal and the value is nonzero. Split one marked wire to increase the marked count by two while keeping a defect. The exceptional equal counts can occur at most once, since a mixed step never decreases the marked count and decreases the other count.

Apply this separately to each earlier wire, marking all its descendants. Previous complete markings persist. In particular one may take $\gamma<1$ in the theorem and then obtain a defective history in which **every current nonzero wire descends from every one of the independent tests**. The construction also permits any finite number of successive stages of independent tests separated by such common histories. It uses no lower bound for the magnitude of the surviving defect. This last fact limits what causal dependence alone says about the probability ratios at the final history.
