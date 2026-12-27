# Tomography from one identity with the sharp leading cost

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Standard three-output gate](2026-12-26-three-sharp.md#the-gate-and-its-minimum) · [Coordinate-root experiment](2026-12-26-three-vector.md#exactly-how-many-applications-identify-the-state-from-the-final-list) · [Exact checks](check_identity.py)

## The bound

Use the single gate
$$
            (X,Y)\mapsto (aSX+bRY,\ bSX+aRY,\ c(SX-RY))
$$
of [Theorem 1](2026-12-26-three-sharp.md#the-gate-and-its-minimum). Start with the single label $I_d$. The readings throughout are exactly $\operatorname{Tr}(\rho\,(\tau X)^*\tau X)$ for one arbitrary Hermitian positive semidefinite $\rho$ of trace one. Let $N_d$ be the minimum number of applications in a fixed experiment identifying $\rho$ from the **single final list**.

**Theorem.** $N_1=0$, $N_2=3$, and for $d\ge3$,
$$
 \left\lceil\frac{3(d^2-1)}4\right\rceil
       \ \le\ N_d\ \le\
       d\left\lceil\frac{\lfloor d/2\rfloor+3}{2}\right\rceil
           +\binom d2+d-1.
$$
In particular $N_d=(3/4)d^2+O(d)$.

For the lower bound use the [two counts for a final list](2026-12-26-three-vector.md#exactly-how-many-applications-identify-the-state-from-the-final-list) with one initial reading. With $s$ splits against zero and $m$ operations on two nonzero labels, the final list has at most $1+2s+m$ nonzero labels. The historical span of the readings has dimension at most $1+2m$, since splits give only known multiples of earlier readings and every operation preserves the operated sum. Both bounds must be at least $d^2$, or one could perturb $I_d/d$ in both signs along a missing Hermitian direction orthogonal to all readings, hence to trace. Adding half the first inequality and a quarter of the second gives the bound.

## Reading a whole cyclic diagonal at once

Write $[P,Q]=\operatorname{Tr}(\rho P^* Q)$ on complex matrices. In formulas below use the marked embedding for all coefficients and labels. At an operation where both input readings and all three output readings are known, one recovers the complex number $[SX,RY]$. The last output gives its real part. Removing the input terms from the first gives twice the real part after multiplication by $\bar a b=-|\tau\epsilon|^4\overline{\tau\epsilon}$, which is nonreal.

Index the coordinate vectors by $\mathbb Z/d$, starting with the sign change at zero and $Se_j=e_{j+1}$. Write $R_i=S^{-i}RS^i$, which changes the sign at $-i$. We recover all the numbers
$$
                T_{i,k}=\operatorname{Tr}(\rho S^{-(i+k)}RS^i)
                       =\operatorname{Tr}(\rho S^{-k}R_i).
$$
For each fixed $k$ these are the sum along a cyclic diagonal minus twice each of its individual entries. In particular
$$
                \sum_i T_{i,k}=(d-2)\operatorname{Tr}(\rho S^{-k}).
$$
Thus all entries on that diagonal can be recovered when $d\ge3$. Since $T_{i+k,-k}=\overline{T_{i,k}}$, take all $i$ at $1\le k<d/2$, and just $0\le i<d/2$ at $k=d/2$ when $d$ is even. These are $\binom d2$ complex tests in total.

At each $i$ start one active label $X_0$ proportional to $S^i$. At the $k$-th step mix $X_{k-1}$ in the first slot with a fresh known nonzero multiple $Y_k$ of $S^i$ in the second. Retain the first output as $X_k$ and leave the others undisturbed. Stop when the required tests for this $i$ end. The initial and reference readings are known, being squared moduli of their coefficients. Hence all intermediate readings are recovered in forward order by subtracting the two undisturbed readings from the operated total.

At this step $SX_{k-1}$ is a known linear combination of
$$
                 S^{i+k},\qquad S^\ell R S^i\quad(1\le\ell<k),
$$
with first coefficient nonzero. This follows inductively from the formula for the retained output. The cross term with $RY_k$ therefore gives a known nonzero multiple of $T_{i,k}$ plus terms involving
$$
                    S^{-i} R S^{-\ell} R S^i,\qquad 1\le\ell<k.
$$
Each of the latter is supported on the cyclic diagonal of step $\ell$. Its trace against $\rho$ is known after the earlier diagonals. Reading the chains in order of $k$ determines every off-diagonal entry.

For $d-1$ values of $i$ use a separate pair proportional to $S^{i-1},S^i$, giving $T_{i,0}$. Trace one supplies the final diagonal entry. No output of these operations is consumed again.

## Supplying the inputs

A first-slot split turns one multiple of $S^j$ into three nonzero multiples of $S^{j+1}$. Follow a single branch for $d$ such splits and repeat this circuit
$$
                    \left\lceil(\lfloor d/2\rfloor+3)/2\right\rceil
$$
times. Each circuit leaves two further copies at each exponent, with known nonzero scalar coefficients. Each exponent needs one initial active label, at most $\lfloor d/2\rfloor$ references, and at most two further labels for the ordinary diagonal. This supplies everything counted in the upper bound.

## Two dimensions

For $d=2$ first split $I$ in the first slot, obtaining $a S,b S,c S$. Mix the first two. The cross term determines the reading of the skew matrix $SR$ up to a known nonzero scalar, so it determines the imaginary off-diagonal entry. Take the first output
$$
                              X=a^2 I+b^2 R S
$$
and mix with $c S$ in the second slot. Again every intermediate reading is recovered from the two undisturbed outputs of the preceding operation. The new cross term divided by $c$ reads
$$
                     \overline{a^2} S R S+
                     \overline{b^2} S R S R S
                   = -\overline{a^2} R-\overline{b^2} S.
$$
The two traces against $R,S$ are real, and the coefficient ratio is nonreal because $a^2/b^2=(\tau\epsilon)^2$. This determines the diagonal difference and the real off-diagonal entry. The three operations attain the lower bound. $\square$
