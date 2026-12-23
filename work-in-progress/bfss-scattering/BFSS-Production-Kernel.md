# A square-integrable kernel for the full production coefficient

The later [uniform production theorem](BFSS-Production-Norm.md) and [unrestricted Einstein comparison](BFSS-Einstein-Production.md) extend the calculation below to the leading operator on all angular packets.

Use the [all-angle amplitude (2)](BFSS-Full-Production.md#1-formula), including the finite recovery (9). Here we give a momentum-space version. In particular there is no extra distribution supported at a final pair coincidence.

### Theorem 1. The coefficient is Hilbert–Schmidt

The physical first production coefficient $\mathcal P$ belongs to $L^2(S^{17}\times S^8)$ with spin indices and exchange projection understood. It defines a nonzero compact operator. The following Fourier rules determine it almost everywhere, including the parts of the kernel not determined by the double residue.

Write $n$ for the unit incoming vector and $(p,r)$ for outgoing spectator and pair momentum in any of the three orthonormal frames, so $p^2+r^2=1$. The two spectator frequencies are
$$
                       q=p-n,\qquad q_x=p+n/2 .
$$
Keep the constants, charge multipliers and ordered spin pairings of (2)–(5) in the all-angle formula. In performing a spectator Fourier integral use the exponential $e^{-i q\cdot x}$ without any additional normalizing factor. Include the normalizations of the free extensions themselves. First impose the ordinary incident projection $P_{\ge4}$, implemented on a kernel by deleting its first four incident harmonic rows in the input variable. Finally use (9) of that formula, a finite combination of bounded maps on either side.

## 1. The term on separated positions

Combine $P_{\rm far}$ and the first integral of $P_{\rm near}$. For each force term use the left action on the outgoing plane wave as in $G_\infty$. Multiply its position coefficient by the corresponding tail on the incident side and Fourier transform in the two Jacobi vectors at the difference of outgoing momentum and incident momentum $(n,0)$ in the incident frame. Derivatives on plane waves have their ordinary symbols. The following prescriptions apply.

* When the charge acts in the initial pair, set the term to zero.
* Otherwise take the two independent pair vectors (force vector and initial tail vector) as position coordinates. Use the inverse absolute Jacobian $(2/\sqrt3)^9$ from the orthonormal Jacobi variables and transform the two factors separately at the dual frequencies. Use radial homogeneous finite parts on each vector, retaining the angular harmonics of the ordinary coefficients off zero. In particular the charge coefficient at derivative order $j$ in its own relative vector has degree $j-10$ and harmonic degree $3-j$. Its transform is a constant times the same harmonic times the radial power $1-j$. The tail transform has degree zero and harmonic degree two. The constants can equivalently be computed by the [homogeneous Fourier formula](BFSS-Threshold-Transform.md#theorem-2-transfer-from-position-to-outgoing-and-incoming-angles) by continuation, or by the radial integrals in (4) of the all-angle formula.

Here is a justification of these rules. In the near sectors the radial subtraction in that formula is the finite part in the small nine-vector. Indeed integrating the normalized annular bump over $\rho\ge\delta$ cuts the small radius off by a smooth profile at $\delta$. Subtracting lower Taylor powers removes just powers of $\delta$ by integration, with no constant change since the logarithmic coefficient vanishes on each axis. On an annulus avoiding the common origin this is the radial finite part on the force or tail vector holding the other coordinates fixed. Changing the complementary vector amounts to a translation linear in the small vector for each fixed value of that vector, so gives the same distribution by changing variables before subtraction. For independent axes this is precisely the tensor product prescription. For the coincident axis use the single radial finite part of degree $j-19$ on that axis. Its logarithmic moment vanishes by parity. The products across the common origin cause no ambiguity on the stated inputs: the largest scaling degree is nineteen in eighteen variables, while at least three Taylor degrees of the incident wave vanish. In detail on a total shell of radius $b\le1$ the homogeneous distributions after scaling to a fixed shell have action bounded by $C b^{18+j-19+3}$ on the two extensions, including the required scaled derivatives. This tends to zero summably. Any contact terms through order one at the common origin also pair to zero. The same finite part can first be taken with compact radial cutoffs at large total radius. Their removal agrees with the original integrals by the large-radius bounds in [the coefficient proof](BFSS-Full-Production.md#3-convergence-of-the-coefficient-formula). For the subtractions at near radius below one the estimates there at large scaled spectator $s$ use $s^{-7/2}$ with the Taylor derivatives and still hold after inserting the cutoffs. At near radius above one the unexpanded estimate and the integrable subtractions suffice.

A cutoff at radius $1/\delta$ convolves the momentum transforms by a Schwartz approximate identity. For distinct axes the bounds on each compact frequency region after convolution are a constant times $1+(|\xi|+\delta)^{-2}$, where $\xi$ is the force frequency. Indeed the other factor is bounded and integration in the independent force frequency against a rescaled Schwartz majorant gives this bound by splitting at $|\xi|/2$. Polynomial growth at infinity is harmless. This gives convergence in square mean by dominated convergence: at fixed $n$ the frequency is a translate of a full rank nine-dimensional projection of the outgoing sphere, with uniformly bounded density. The other frequency vanishes only on a null set.

For the coincident axis the transform has a spectator delta and an internal factor of nonnegative degree $10-j$, bounded on compact sets. The regularization is bounded by $C_M\delta^{-9}(1+|q|/\delta)^{-M}$. Uniformly in $n$ the measure on the outgoing sphere satisfies
$$
       |\{|p-n|\le b\}|\le C b^{25/2}\quad(0<b<1).
 \tag{1}
$$
Indeed the marginal on the ball is proportional to $(1-|p|^2)^{7/2}dp$, and $1-|p|^2\le2b$ there. Thus the regularized term tends to zero in distributions against bounded tests. This proves the first rule without pulling a delta back across a critical point.

## 2. The internal and state terms

For the second integral of $P_{\rm near}$, $P_{\rm corr}$ and $P_{\rm state}$ take the indicated coefficients **before** integrating the scaled spectator $x$. Use plane waves on both sides, keeping the angular average implicit. Each resulting term has spectator factor
$$
                  e^{-i q_*\cdot x}\,|x|^{-m} a(\widehat x),
      \qquad q_*=q\ \text{or}\ q_x,\qquad 0\le m\le10 ,
 \tag{2}
$$
times a momentum polynomial and a fixed spin tensor. In the state term a bounded pair-direction multiplier from (4) of [the outgoing lift](BFSS-Outgoing-Pair.md#1-expansion-and-inverse) is allowed as well. Evaluate the $x$ integral by Fourier transformation of this homogeneous coefficient, taking ordinary radial finite parts at zero when $m\ge9$. For $m=0$ the term is constant in direction and its transform can be omitted. For $m>0$ the transform for $q_*\ne0$ obeys
$$
    C |q_*|^{m-9}(1+|\log |q_*||)
 \tag{3}
$$
on bounded frequencies, with a logarithm needed only at nine and ten.

To check (2), a derivative on a free wave contributes a momentum and consumes one unit of weight. The Taylor monomials in the near plane wave likewise consume one per power of $r$. Every remaining unit at order ten gives one inverse spectator radius. An outer half step is allowed during the computation, but only integer inverse powers occur after contraction at total weight ten, since momentum powers are integral. In a crossed incident term the other tail already consumes nine inverse radii, and its spectator argument starts at $-x/2$. Thus $m\ge9$ there. The $W$ coefficients integrate absolutely with any fixed number of spectator direction derivatives on the tensors: the $W^{-1}$ savings in [estimate (8)](BFSS-Full-Production.md#3-convergence-of-the-coefficient-formula) apply before inserting the free waves, by the same minimum-distance and moving-section counts. The analogous state integral uses $W^{-9+3\eta+2\epsilon}$ on dyadic shells. All angular tensors are smooth in spectator direction. For $m\ge9$ the Taylor ambiguity at $x=0$ has derivative order at most $m-9$; the incoming wave has lost at most $10-m$ derivatives and retains at least $3-(10-m)>m-9$ vanishing orders. Hence the high input projection removes this ambiguity. Bound (3) follows by scaling the finite parts and integrating by parts at infinity off zero frequency. Since $m>0$ their momentum extensions have degree greater than $-9$ and no point distributions at frequency zero.

## 3. Combine the two Taylor coefficients first

There is a useful simplification at the most singular powers of (2). Do **not** estimate the Taylor coefficients of the separated incident wave and its correction individually here. In the second integral in (4) of the full formula and in $P_{\rm corr}$ use the same near partition and annular bump, both in the singleton variables, then compute both actual pairings in the binary chart. Keep the subtracted homogeneous expression in free variables.

To justify this change, in the exact integral $k[G,D]$ one can insert the singleton near cutoff since the complementary part is $o(k^{27/2})$. In that part $W\asymp R$ in the binary chart on separated support, so the correction has the extra gain $R^{-9+2\epsilon}$ compared with the tail, for bounded scaled radii away from zero. For domination use the product estimates of Section 3 of the full formula for $K_W$: at comparable distances the shell bound divided by $k^{27/2}$ is at most
$$
            C R^{-9+2\epsilon}s^{-1}
             \begin{cases}s^3,&s\le1,\\
                s^{11-17/2-4},&s>1 ,
             \end{cases}
$$
where $s=kR$. The incoming spectator in this binary correction is $c$ or $-c/2$, so both give sphere decay. This bound sums with vanishing limit. Use a near partition with plateau overlapping the binary chart of the same pair and disjoint from the other binary corrections. Inside the near integral the change of annular bump preserves the exact integral by $\int\chi\,dW/W=1$. All shell estimates and expansions for the correction still hold since the two radii are comparable on this support and the inserted smooth cutoff has the same ratio derivative bounds by [the nested slice change](BFSS-Nested-Wave.md#2-passage-between-slices). For fixed $W$ the actual integrals defining $H_W$ in the two coordinates are identical, so their integrated coefficients agree by uniqueness. The estimates on $H_W-H_\infty$ apply also in the new coordinates: at zero scaled normal displacement the centers agree and the ground contraction is unchanged by the linear normal projection and change of density. Every difference from that limit gains $W^{-3/2}$ with ratio derivatives, by the scaled equations there. In particular these operations compute the same order-ten coefficient. The inserted cutoff can contribute extra inverse spectator powers but carries no momentum. At fixed $x\ne0$ the binary cutoff in $D$ is on its plateau in the expansion.

**Derivative counts.** Let $b$ count near momentum factors in the coefficient, excluding the outside shell charges. Write a spectator derivative acting on the incident extension as one incident momentum, and likewise on the outgoing extension. Before multiplication by the outside shell charges there are $10-m$ momentum factors in all. We claim
$$
 \begin{array}{c|ccc}
      m&0&1&2\\ \hline
   \text{condition}&\text{constant in direction}& b\ge4 & b\ge2 .
 \end{array}
 \tag{4}
$$
The homogeneous subtraction satisfies this immediately since the near charge differentiates only the near vector, the far charges already carry inverse powers at least seven, and the near incident tail uses no spectator derivatives.

For the actual product in the binary chart the direct incident wave is now precisely the [ninth lift](BFSS-Ninth-Lift.md#theorem-2-simultaneous-cancellation-below-ten) through weight nine, including intermediate half steps. At ten its fast coefficient in the moving decomposition still agrees, and the slow coefficient comes from the separated wave. The following counts spell out what is needed.

* The slow terms of positive index require at least two inverse powers, and have order at most six. Before conjugation their order at $j$ is at most $j-3$ and the last center change has weight eight and order at most six. A fast term with a spectator derivative requires at least two inverse powers as well. Through index six this follows from the [early count (11)](BFSS-Three-Color-Lift.md#4-formal-recursion-with-two-different-complementary-spaces). Subsequently a fresh free derivative from a fast term costs increment $3/2$. A slow term passed to the complement costs at least $3/2$ for an existing derivative, and at least three for adding one. Right effective terms of weight $i$ add at most $i-3$ orders with increment $i+1/2$. These rules preserve the two-power requirement. In fact before conjugation the fourth fast derivative needs index at least $15/2$, the fifth at least nine and the sixth at least $21/2$, by these same increments and the bound $i-3$ for incoming slow corrections. Right changes of weight $p=2,\ldots,8$ add at most $p-2$ orders. They give at most six orders through index ten: for a single change at $p=8$ the preceding fast index is at most two with order zero, and for $p\le7$ the preceding fast order is at most $\max(0,8-p)$ using the two-power bound. Two or more changes obey the same count by addition. Moving factors add no derivatives.
* At ten the extra separated slow coefficient has order at most five because there are at most three original derivatives and each shift derivative costs three weights including the derivative. Indeed with $j$ original and $h$ shifts, $j\le3$ and $j+3h\le10$. This also shows that the separated defect through ten has order at most six **on the binary input** by using $j\le4$. Consequently the state term $F_{10}$, which can use one more derivative on the incident corrections, has order at most seven and $m\ge3$.
* In the outgoing defect a spectator derivative costs positive inverse power. In the singleton coordinates this follows directly by the isolated cluster limit of the charge recursion. After cancellation of the leading fast term, the residual uses charge indices at least one acting on the finite series. At the limit the free spectator derivative commutes through the internal lift and cancels on the right, by [cluster decoupling](BFSS-Separated-Forces.md#4-the-limit-with-just-one-pair-at-finite-separation). Neither the normal cutoff nor its limiting commutator differentiates the spectator wave. The passage to the binary chart introduces at least two inverse powers per extra spectator shift derivative. Thus for $m\le2$ the outgoing factor can have at most five spectator momenta. At zero inverse power its contraction with the incident leading section is the isolated internal contraction independent of spectator direction. This follows also by projecting the charge equation at fixed internal variables, since the leading fast charge on the next coefficient projects to zero. The limiting annular cutoff is independent of the spectator direction.

It follows that at $m=1$ at least $9-5=4$ factors are near. At $m=2$ if any incident momentum occurs it consumes both inverse powers, so no outgoing spectator derivative occurs and at least $8-6=2$ factors are near. With no incident momentum at least three are near. This proves (4).

## 4. The norm estimate

For $m=0$ the constant gives a spectator delta, omitted by (1) just as for the coincident axis. For $m=1,2$ use $|r|^2=1-|p|^2\le2|q|$. By (4) the singular powers in (3) reduce to at most $8-4/2=6$ and $7-2/2=6$ respectively. All other direct terms have exponent at most six already. Their squares are integrable by (1) since $12<25/2$. The crossed terms with $m\ge9$ have at most logarithmic singularities at $q_x=0$ and the spectator density is bounded. These bounds also justify the Fourier evaluations by spatial truncation: for the nonconstant terms convolution at scale $\delta$ gives the same power bounds with $|q_*|+\delta$ replacing $|q_*|$ locally, plus a harmless bounded term. This follows by splitting the convolution as in Section 1, using local integrability in dimension nine. Powers of $r$ outside the transform remain attached to the external wave. The radial finite parts at the origin are understood before taking this limit. The estimates permit dominated convergence against the tests, so no additional distribution occurs on any exceptional set.

The projection on the incoming side and the finite Clifford recovery preserve Hilbert–Schmidt class by the ideal property. Nonvanishing follows from [the physical double pole](BFSS-Production.md#5-why-the-angular-tests-see-the-double-pole). This proves the theorem. $\square$

This gives the amplitude as a kernel on **all** angular $L^2$ data. The asymptotic expansion of the physical operator in [the distribution theorem](BFSS-Full-Production.md#theorem-1-first-amplitude-without-angular-exclusions) still uses fixed smooth tests. A norm estimate on the coefficient alone does not justify a norm limit of the rescaled scattering blocks.

[Finite checks](checks/check_bfss_production_kernel.py) test the derivative budgets and integration margins.
