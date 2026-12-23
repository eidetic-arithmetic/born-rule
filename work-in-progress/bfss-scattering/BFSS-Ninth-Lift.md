# The binary charge lift through weight nine

At size three the internal pair is allowed to escape to infinity. We construct all the binary coefficients needed before the first possible weight-ten projected charge interaction. Two potential contact obstructions occur because the spectator dimension is nine.

## 1. The two contact weights

### Lemma 1. Division at nine and ten

Let $D_v=\theta(\gamma(p)v)$ act in the irreducible spectator module, $h=p^2/2$. Let $M$ have smooth homogeneous coefficients of weight $m=9,10$ and differential order $d\le7$, with
$$
                 [D_v,M]+[A_v,h]=0
$$
off the origin for every unit $v$, with $A_v$ homogeneous of weight $m-1$. Require rotation invariance of $M$ at ten only. Then $M=[h,X]$ there for a homogeneous weight-$(m-2)$ operator of order at most $d-1$. If $M=\{D_v,A_v\}$ and all coefficients of $A_v$ decay, then $A_v=[D_v,X]$.

**Proof.** Extend by homogeneous finite parts and work at real transfer $q=p'-p\ne0$, mean $a=(p'+p)/2$. The defect is point-supported in position. Its Fourier kernel is a polynomial of total degree $m-8$, since each right derivative of order $j$ leaves a coefficient of scaling degree $m+1-j$ and the finite-part scaling anomaly is at most logarithmic. A polynomial with this generalized homogeneity has ordinary homogeneity. Thus on $p'^2=p^2$,
$$
               D_v(p')M-MD_v(p)=C_v(p',p).
 \tag{1}
$$
Here $M$ denotes the Fourier kernel, polynomial in $a$.

At nine write $C_v=F_v(p')+G_v(p)$ with linear summands. Left multiplication by $D_v(p')$ plus right multiplication by $D_v(p)$ gives zero on shell. Polarize in the charge labels (take the extensions linearly, using the given $M$ and the linear identities for a basis). For a unit label the quadratic polynomial is therefore $(p'^2-p^2)T_v/2$ with a constant matrix $T_v$, by irreducibility and real density. Comparing pure terms and using the Clifford square gives
$$
           F_v(p')=D_v(p')T_v,\qquad G_v(p)=-T_vD_v(p).
$$
For general labels put $T(v)=2D_v(n)F_v(n)$ at any fixed real unit momentum $n$. It is quadratic and independent of $n$, and equals $v^2 T_{v/|v|}$ for real nonzero $v$. Thus on complex labels with $v^2=0$,
$$
             D_v(p)T(v)=T(v)D_v(p)=0
 \tag{2}
$$
for all $p$, by clearing the factor $v^2$ in the two linear formulas.

Here is a degree obstruction specific to (2). Split the real labels into the two eight-spaces of $\gamma_9$. Take $v=(s,i t)$ for arbitrary real unit vectors in these spaces. For $j\le8$ write the upper off-diagonal block of $\gamma_j$ as $A_j$. The vectors
$$
                 (i A_j t,A_j^t s),\quad 1\le j\le8
$$
span a maximal isotropic graph since both lists without $i$ are orthonormal by the Clifford relations. In the generator space call the first summand $U$ and the second $V$. The common left kernel is a spinor line, and the common right kernel is a dual-space line, by the exterior model. Hence the matrix space satisfying these eight two-sided equations has dimension one.

Fix $s$ and rotate $t$ to $t\cos\phi+t'\sin\phi$ for an arbitrary perpendicular unit $t'$. On $U$ the graph rotates by $\cos\phi+J\sin\phi$, where $J A_j t=A_j t'$. This is an orthogonal complex structure by orthonormality for all $\phi$. Its spin lift $g(\phi)$ has extreme frequencies $\pm2$ from the four rotating planes. If $K$ is a nonzero matrix on the initial solution line, all solutions on the circle are multiples of $g K g^{-1}$. Both extreme Fourier coefficients at $\pm4$ of this conjugate are nonzero. Indeed the column spinor generates the whole module under the Clifford algebra of $V$ alone. On that spinor each generator of $U$ can be replaced by a generator of $V$ times a scalar by the graph equations, moving it past $V$ letters by anticommutation. Full Clifford irreducibility proves cyclicity. The same holds for the row on the right. Since $V$ commutes with this even rotation, both the column and row have nonzero projections at every occurring frequency, in particular both extremes. Their outer product proves the assertion.

The scalar multiplier for $T(v)$ on this circle is a Laurent polynomial, obtained by applying a fixed functional to $g^{-1}T(v)g$ (conjugation has integer frequencies). If nonzero the resulting matrix polynomial would have frequency width at least eight. A quadratic in $v$ has width at most four. Thus $T(s,i t)=0$ for all unit choices. Changing one sign kills the mixed part and varying the two units independently shows that $T(v)=v^2 T_*$ for one constant matrix. Now $M-T_*$ intertwines on shell and has mean degree less than eight. It vanishes there by [the real rank bound](BFSS-Many-Center-Division.md#lemma-2-degree-along-a-ray-in-the-shell).

At ten use [the finite harmonic separation](BFSS-Separated-Forces.md#3-the-two-color-exclusions-at-weights-fourteen-and-seventeen). The logarithmic part and the part with a factor $|q|$ times a rational kernel vanish on shell by (1) and the same degree bound. The remaining restriction has form $P/(q^2)^r$ of numerator degree $1+2r$. For $r>0$ at a nonzero null transfer and $a\perp q$, $a^2\ne0$, the polynomial $P(tq,a)$ intertwines at $a\pm tq/2$ by clearing the denominator. Its trace is constant in $t$ by rotations fixing $a$ and scaling $q$. At zero this trace vanishes because it is an invariant of odd degree in one vector. A first nonzero coefficient would commute with every $D_v(a)$ and hence be scalar, impossible with zero trace. The [prime incidence ideal](BFSS-Transfer-Residue.md#3-extending-from-perpendicular-pairs) cancels a factor of $q^2$ modulo $a\cdot q$ and one can average the new numerator over rotations. Repetition gives a polynomial on shell.

At both weights the compatibility polynomials of [local division (8)](BFSS-Many-Center-Division.md#3-turning-the-algebra-into-a-local-differential-identity) are now polynomial in transfer off zero. On the punctured position space they can only be polynomials, which vanish by degree $-m$. The [ray construction](BFSS-Many-Center-Division.md#4-integrating-the-equations-without-crossing-a-collision) gives $X$. Finally $A_v-[D_v,X]$ anticommutes with $D_v$, so commutes with $h$ and is a decaying Killing tensor, hence zero. $\square$

## 2. Growing internal solutions

### Theorem 2. Simultaneous cancellation below ten

In the [three-color coordinates and shell classes](BFSS-Three-Color-Lift.md#1-coordinates-and-conclusion) there is a rotation-equivariant formal lift
$$
 T=L\left(\Phi+\sum_{i=2}^9 U_i\right)
              +(1-P_L)\sum_{j=3/2,2,\ldots,10}V_j
$$
such that $Q_vT-TD_v$ vanishes at all weights below ten, for every label. One can take
$$
     U_i\in\mathcal B_{i-3/2},\qquad V_j\in\mathcal B_{j-3/2},
     \qquad \operatorname{ord}U_i\le i-2,\quad
            \operatorname{ord}V_j\le\lfloor j-3/2\rfloor .
$$
These are shell bounds on the actual internal coefficient functions. At weight ten the projected residual has a finite pairing with $\Phi$.

**Section choice.** Use for $L$ the normalized average of the sections in [Section 3 of the lift](BFSS-Three-Color-Lift.md#3-the-moving-section-and-coefficient-bounds) over the unit testing label. Use their common phase at zero, extended by positive overlap with the scalar-center vacuum. On commuting internal tuples they agree, using the common parallel phase there (equivalently use radial parallel continuation from zero for each section). Normalization is smooth on a small tube by compactness. This section need not be a fast kernel for noncommuting tuples. The counts in items 1–4 of that section use only the common kernel at zero, normal and spin parities, smooth oscillator bounds, agreement on the commuting locus and zero Berry covector there. The last condition persists by differentiating the normalized average at points of agreement. Thus all four counts apply.

**Recursion.** Use [the two complementary equations (8)–(10)](BFSS-Three-Color-Lift.md#4-formal-recursion-with-two-different-complementary-spaces), first retaining the effective charges $A_v=D_v+\sum_{i=3}^9 a_{v,i}$. The square identity is [OpenAI Proposition 2.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). With the displayed classes the fast residual at weight $\lambda$ has class $\mathcal B_{\lambda-1}$, so the fast step gives the stated class at $j=\lambda+1/2$. The projected input $b_{v,i}$ before the internal solve has class $\mathcal B_{i-5/2}$ by items 3–4. In particular the free center commutator on $U_{i-1}$ has precisely this bound, and right effective terms cost at least three weights without internal growth. The internal shell norm of $b_{v,i}$ is therefore $O(W^{i-7})$. Its zero-state pairing converges also at $i=10$.

For $3\le i\le9$ take $a=6-i$ and solve
$$
 q_{v_0}U_i=-(1-P_\Phi)b_{v_0,i},\qquad \Phi^* U_i=0 .
$$
Use [weighted Fredholm theory](BFSS-Weighted-Charge.md#theorem-1-exact-exterior-bound-fredholm-criterion-and-index) at $a\pm1/4$ exactly as in [the endpoint shell argument](BFSS-Breakup-Bound.md#theorem-3-a-rate-independent-of-the-threshold-transform-power). For negative weights the same bounded inverse on the indicated complement follows by the bounded inverse theorem since both weights are in $(-9/2,7/2)$, the kernel and cokernel are the state line, and the functional $\Phi^*$ is continuous on the domain and target by the absolute tail. The two inverses agree on common data by nesting and uniqueness. This gives shell norm $O(W^{i-6})$ and the same local word estimates by the inhomogeneous shell equation. All direction derivatives use the same inverses.

To check the simultaneous step with growing solutions, the compatibility from (8) gives independence of $q_v b_{v,i}$ modulo $\Phi$. Its pairing with $\Phi$ is zero since the cutoff error is $O(W^{i-7-1-9/2})$. Thus the distribution
$$
             q_v U_i+(1-P_\Phi)b_{v,i}
$$
is killed by $q_v$ by the common internal square. Its shell norm is $O(W^{i-7})$ by applying the equal charge norms to a slightly enlarged shell cutoff of $U_i$. It belongs to $L_{7-i-1/4}$, whose zero solutions are multiples of $\Phi$ by the same Fredholm theorem. Its pairing with the state vanishes, using the derivative-of-cutoff error $O(W^{i-6-1-9/2})$. Hence it vanishes. Uniqueness with this normalization gives rotational covariance despite the auxiliary $v_0$. The fast solve is already unique on its complement. This completes the induction through $19/2$.

**Orders and conjugation.** Before center changes take orders $i-3$ for $U_i,a_{v,i}$ and $\lfloor j-3/2\rfloor$ for $V_j$ as upper bounds. For the fast equation the first derivative from the leading section starts at lift index three. A new derivative on a previous fast term adds at least $3/2$ to its index, and a right effective term of weight $i$ adds at most $i-3$ derivatives. On a slow correction the free slow part stays on the line and the other fast costs are those on the leading section. In projection a fast term of index $j$ costs at least one further weight, or $5/2$ with an extra center derivative. Thus at integer $i$ its order is at most $\lfloor i-1-3/2\rfloor=i-3$ or smaller. The compressed section defect adds at most $\lambda-3$ derivatives at weight $\lambda$, and the free center commutator adds one derivative at one weight. This proves the orders.

The effective squares agree through ten by (8). At ten project by $\Phi^*(L^0)^*$, which kills the next fast multiplier and the internal derivative of the residual by the same cutoff estimate (even the full class $\mathcal B_9$ gives $O(W^{-1})$). At the first remaining charge weight $i$, $M=\{D_v,a_{v,i}\}$ is therefore common, of order at most $i-2$. Use [the Fourier division proof](BFSS-Exterior-Charges.md#lemma-2-removal-of-the-two-lower-weights) for $i+1\le8$ and Lemma 1 at nine and ten. The quotient $X_{i-1}$ has order at most $i-3$. Conjugate the effective operators by $\exp X_{i-1}$ and multiply the lift on the right by $\exp(-X_{i-1})$. The first commutator with the free charge equals the negative correction in the conjugation, so higher commutators preserve the stated effective order counts. All changes are equivariant by uniqueness of the decaying quotient. The lift orders and classes in the statement follow by adding the weights and orders. Truncating again is legitimate since the first omitted slow term starts at ten and the first omitted fast term at $21/2$. This proves the assertion. $\square$

## 3. Why an overlap estimate is still needed

On $W\asymp R$ even $R^{-9}U_9$ can have shell norm $R^{-6}$ by this theorem. A cutoff derivative then costs $R^{-7}$, well short of the weight ten needed for the optical problem. One must compare the two lifts before cutting. The [eight-label test](BFSS-Overlap-Rigidity.md#theorem-2-rigidity-through-four-additional-inverse-powers) concerns exactly the possible discrepancies. The current result supplies the inner equations, without estimating the transformed separated lift.

[Checks](checks/check_bfss_ninth_lift.py) cover the indices and the spin frequencies used above.
