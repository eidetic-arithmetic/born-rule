# Testing production with all outgoing pair harmonics

Use one real unit charge label in the physical size-three BFSS system of [OpenAI, Proposition 2.1 and Theorem 1.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). The internal pair zero state is $\Phi$. Use [the production conventions](BFSS-Production.md#1-result) and write
$$
 A=I^{(3)}_6\Gamma_{3,k}^*,\qquad G=QA-kA d_3 .
$$
In a binary chart use $c,Y,t,R,W$ of [the nested wave](BFSS-Nested-Wave.md), and $s=kR$. Write $(x,r)$ for unit triple momentum in that chart, spectator first. Thus $d_3=D(x)+d_y(r)$ with the graded convention. For a smooth output $g$ the free input locally uses the integral of
$$
          k^8(2\pi)^{-9} e^{ik x\cdot c}e^{ik r\cdot y}g(x,r)
 \tag{1}
$$
over the unit sphere. Use the fixed conversion from labeled to local measure in every chart (factor $\sqrt3$ relative to the internal full labeled pair norm).

### Theorem 1. A comparison without pair moment conditions

There is an additive wave $J$ in the binary tubes, specified below, with
$$
   \|(1+k\langle X\rangle)(G+QJ-kJ d_3)g\|\le C_g k^{13/2}.
 \tag{2}
$$
This holds also for $d_3g$, with finitely many smooth seminorms and no support exclusions. At fixed $k>0$ the wave change and charge have a position moment. The leading term of $J$ on bounded internal regions is given explicitly by (4) below.

## 1. Expansion and inverse

Remove the prefactor and spectator exponential in (1). Count $k$ as one spectator weight, together with the usual powers of $R^{-1}$. Use $L$ of [the ninth lift](BFSS-Ninth-Lift.md#theorem-2-simultaneous-cancellation-below-ten). At fixed internal variables expand $A$ and $G$ as in [the nested proposition](BFSS-Nested-Wave.md#proposition-1-nested-expansion), now with near plane wave in place of the near tail. At weight $j$ the two shell costs after stripping the monomial $R^{m-j}k^m$ are
$$
                      W^{j+9/2},\qquad W^{j-11/2}
 \tag{3}
$$
respectively. Indeed the missing tail adds nine to the internal indices. Taylor derivatives of the near exponential cost $W$ with each $k$. A detached spectator derivative in the lift or defect saves at most one $W$ as before. Use the same outer parity and the same unexpanded normal cutoff. Denote the expansion of $L^*A$ by $A^s_j$. At zero this is $I^{(2)}_6 1$ with the limiting cutoffs, applied to the even internal data. Throughout use the exchange average of the two plane waves at $r,-r$ with the induced spin permutation. In particular all maps have physical internal outputs. At integer $j=1,2$, the leading part of $A^s_j$ is the scalar near lift of $(ik r\cdot y)^j/j!$. All other coefficients gain $W^{-3/2}$ over the first bound of (3), including the monomials with fewer powers of $k$. This is the commuting-limit argument of [the preliminary bound](BFSS-Matched-Breakup.md#1-subtract-before-cutting): at $W^{-3/2}=0$ the external density and vacuum contraction is one for every separation ratio, and the only dependence left at positive weight comes from Taylor expanding the near plane wave.

Correct the expansion by $L\sum_{j=0}^2 U_j+(1-P_L)\sum_{i=1/2,1,\ldots,3}V_i$, using the same monomial convention. We cancel the defect through weight $5/2$. Fast cancellation at $\lambda$ uses the reduced fast inverse for $V_{\lambda+1/2}$, with fixed complement at ratio zero. In the **total** wave the fast coefficients at $1/2,1$ vanish, since the leading wave is on the line, its internal charge stays there, and the first off-line coupling of a slow term costs at least one. The total projected equations through two are thus just those of $q+D$: the compressed defect starts at three and a complementary input costs at least one further weight to project. Write $S_j=A^s_j+U_j$ for the total slow coefficients. In particular the required leading equation is $q S_0=0$.

Choose the simultaneous constant completion $\Xi$ of [the internal spectral density theorem](BFSS-Local-Spectral-Density.md#theorem-1-threshold-expansion-and-simultaneous-constant-solutions) with its radial pairing against $\Phi$ set to zero. This pairing vanishes by rotation invariance since the constant even spin space has no trivial summand. In formulas $\Xi$ includes the spectator identity and the internal constant projection. Put
$$
        U_0=\Xi+\Phi M(r)-I^{(2)}_6 1,\qquad
        M(r)=H(r)\,d_y(r)^{-1}\quad(r\ne0),
 \tag{4}
$$
where the flux map $H$ is defined next. The first correction has shell bound $W^{-9/2+\eta}$ for arbitrarily small $\eta>0$ by [the crossed constant argument](BFSS-Deep-Overlap.md#lemma-2-crossed-constant-correction). The value at $r=0$ can be set to zero for $M$.

## 2. Computing the solvability conditions

For a radial cutoff $\rho_L=\rho(|Y|/L)$ equal to one near zero and zero outside a compact interval, define
$$
 H(r)=\lim_{L\to\infty}
          -\langle\Phi,[q,\rho_L]\,J_2(i r\cdot y)\rangle_Y .
 \tag{5}
$$
Here $J_2$ is the scalar near ground lift, with the exchange convention above. The limit is linear in $r$. Indeed the commutator is the radial Clifford symbol times $-i\rho'/L$, and the [absolute tail](BFSS-Bound-State-Tail.md#theorem-1-absolute-tail-and-sharp-moment) can be used with error $O(L^{-3/2})$ in this pairing. Replacing the physical radial direction by the near center direction costs the same by oscillator moments. The radial integral of the remaining homogeneous expression is independent of $L$ and uses $\int\rho'=-1$. In particular $M$ is bounded and even in $r$, a quadratic on the unit direction, and even in spin. More explicitly the internal Clifford factor in (5) carries the spectator grading and the same grading occurs in $d_y(r)$, so their product acts as spectator identity. Thus $S_0$ commutes with the spectator Clifford action.

At one the required equation is
$$
                 qS_1=k S_0 d_y(r).
$$
The discrepancy before adding $U_1$ has shell size $W^{-9/2+\eta}$ in the monomial convention, by (3) and the correction at zero. In taking its pairing with $\Phi$ use a radial cutoff on the two potentially growing terms separately. Transferring $q$ to the state yields $kH(r)$ by the expansion of $A^s_1$. The right side gives $kM(r)d_y(r)$, exactly equal, since $d_y(r)^2=r^2/2$. Thus the discrepancy is in the range of the [weighted inverse](BFSS-Weighted-Charge.md#theorem-1-exact-exterior-bound-fredholm-criterion-and-index) at $7/2-2\eta$. Solve for $U_1$, then fix the state multiple by imposing zero radial pairing on $S_1$. The pairing exists because the leading linear term has zero angular pairing and the remaining shell bound $W^4$ for $A^s_1$ is integrable against $\Phi$. Equivalently the leading term has odd internal fermion parity. This gives $U_1$ of shell size $W^{-7/2+2\eta}$.

In fact $S_1$ has only the monomial $k$, with coefficient independent of $c$ and $x$ and intertwining spectator Clifford action. To see this, differences with the same linear leading data solve the homogeneous equation, with shell size at most $W^4$ and zero radial pairing. The [weighted kernel table](BFSS-Weighted-Charge.md#theorem-1-exact-exterior-bound-fredholm-criterion-and-index) at $-17/4$ leaves just the state, excluded by normalization. Apply this also to the coefficient of $R^{-1}$, which has zero leading data and zero right side. For the spectator statement, the spectator grading on the two sides of the internal equation cancels, so the solution with the specified linear data is obtained by tensoring the internal solution with the identity. The dependence in $r$ is linear since $M(r)d_y(r)=H(r)$.

The required equation at two is now $qS_2=kS_1d_y(r)$. The right side pairs to zero. The flux for $A^s_2$ vanishes: the leading quadratic in the near vector is even and the radial Clifford factor is odd in that vector. Its nominal $O(L)$ size times the $O(L^{-3/2})$ relative error tends to zero. The other terms in $A^s_2$ have the same improvement. This proves solvability at $5/2-3\eta$, giving $U_2$ of shell size $W^{-5/2+3\eta}$ by the same inverse. Take the solution perpendicular to the state.

For clarity, in these estimates the right sides for the **corrections** are obtained by using (3) for the original defect and adding the defects of the earlier corrections. As in [the fast induction](BFSS-Matched-Breakup.md#1-subtract-before-cutting), the fast terms have bound $W^{i-6+3\eta}$. A fast inverse at index $i$ uses the original source of size $W^{i-6}$, or a slow coupling of added weight $p$ with growth $W^{p-1}$, or an internal derivative on a previous fast term costing $W^{1/2}$. Projection of a fast term costs at least one weight with growth at most the added weight minus one. Half-integer projected terms vanish by reflection. The local inhomogeneous word estimate applies at each inverse. These counts justify the discrepancy bounds used for the two slow solves. Take $0<\eta<1/20$.

## 3. Physical remainder

Use these corrections with the moving factors unexpanded, the binary tube cutoffs of [the matched wave](BFSS-Matched-Breakup.md#4-a-single-physical-test), and restore the spectator phase and integral (1). This defines $J$. For $z=kW\le1$ the full corrected source on a tube shell satisfies
$$
 C_g k^8 R^{9/2} R^{-3} W^{-5/2+3\eta}
                  (1+s)^3(1+s)^{-17/2}.
 \tag{6}
$$
In this estimate take $W\le\epsilon R$. For the unshifted correction the first remaining weight is three, with the shell bound just obtained by the same fast counts. The correction contains at most two powers of $k$ in a wave coefficient: a complementary term at index three could use a third derivative only if its driving term at $5/2$ already had three, impossible. Cutoff differentiation at $W\asymp R$ costs $R^{-1}$, giving (6) as well. For the original defect use Taylor expansion through $5/2$ as in (3), leaving the remainder at three. Extra powers of $kW$ for higher derivatives are bounded by one. Derivatives of the free plane wave at intermediate shifts give the sphere decay in (6) since the spectator position remains comparable to $R$. For coefficients with $M(r)$, integrate over the direction of $r$ first. Its angular factor is a smooth quadratic on that direction. Conditional integration of a smooth test over that direction, even after multiplication by this quadratic, gives a smooth function of $x$ up to $|x|=1$ by even Taylor expansion in $|r|$. The density is $(1-|x|^2)^{7/2}$, so ordinary sphere stationary phase applies by lifting the averaged function back to the sphere. This gives the same bound with fixed derivatives. All estimates include the normal tails by oscillator moments.

For $z>1$ use the correction bound directly term by term (without cancellation), with weight $\lambda\le 4$ for the first-order action on the finite lift, internal power $W^{\lambda-11/2+3\eta}$ and at most three powers of $s$. For terms of weight below three the factor $(R/W)^{3-\lambda}$ relative to (6) is at most $s^{3-\lambda}$, and the actual monomial degree is at most $\lambda$, so (6) still bounds them. Higher Taylor remainders have the matching ratio $W/R$. The original defect costs $C_g k^8 R^{9/2}W^{-11/2}(1+z)^4(1+s)^{-17/2}$, by the separated estimate with ordinary stationary phase. This also applies in comparable regions at every $z$ with $W\asymp R$. For $z>1$ it is bounded by (6) times $C(1+s)$, using $R/W\le s$ and $z=sW/R$. In the comparable small region it is bounded by (6) with $W\asymp R$. Bounded shells cost $O(k^8)$. Summing (6) with the position factor in (2) gives $O(k^{13/2})$ since after extracting that power the radial exponents are $3/2$ at zero and at most $-2$ at infinity before the extra position factor (directly $3/2+3-17/2+1=-3$). This proves (2). At fixed $k$ the uncharged correction has the same sphere decay with at most two powers of $s$ and summable internal norms, giving a position moment for it and its charge. $\square$

### Corollary 2. Reduction to direct pairings

Let $f$ have ordinary degrees at least four and $g$ be arbitrary smooth triple data. Use $C,F,d$ from [the production calculation](BFSS-Production.md#2-test-from-the-three-particle-side), and define
$$
 \mathcal D_k(g,f)= k(\langle Gg,Cdf\rangle+\langle Gd_3g,Cf\rangle)
           + k(\langle Jg,Fdf\rangle+\langle Jd_3g,Ff\rangle).
 \tag{7}
$$
Then $\langle g,B(k)f\rangle=-2\pi i\mathcal D_k(g,f)+O_{f,g}(k^{14})$.

**Proof.** Apply the reverse stationary proof there with $A+J$. The uncorrected wave $A$ is admissible on smooth tests even at coincidences. For fixed $k>0$ the uncorrected defect costs $O_k(R^{-4})$ on large shells by (3) before cancellation, using the sphere decay and summing $W^{-11/2}(1+kW)^4$. A further charge costs at most $O_k(\sqrt R)$ on each such shell. The packet identification follows by density of separated velocity data and the uniform Sobolev bound of the differential lift. The change by $J$ is a graph change and can be made after obtaining the stationary identity. Transfer its direct charge to $C$ by cutoff integration. The terms with $d_3^2=d^2=1/2$ cancel, yielding (7).

Write $G'=G+QJ-kJd_3$. In the reverse resolvent correction use $\|k w F\|=O(k^{15/2})$ by [the matched source bound (6)](BFSS-Matched-Breakup.md#4-a-single-physical-test) with three Taylor degrees left. Thus the reduced $k^2 R$ form costs $O(k^{14})$ by (2) and the two spatial weights. For $k Q R$ put $Q^{-1}$ on $F$ as in the production proof, giving the same bound. For the omitted global state pole the size-three zero state has shell norm $O(R^{-9/2})$ by [the binary tail theorem](BFSS-Binary-Tails.md#theorem-1-expansion-in-the-physical-norm), so (6) gives state projection $O(k^8)$ on $G'$. Multiply by $\|F\|=O(k^{13/2})$. These estimates prove the corollary. $\square$

[Finite checks](checks/check_bfss_outgoing_pair.py) cover the shell exponents and inverse margins.
