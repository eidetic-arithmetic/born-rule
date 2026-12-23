# Eight extra orders of overlap for the incident pair

### Theorem 1. Almost nine additional powers

In the **direct** part of [the matched lift (1)](BFSS-Matched-Breakup.md#1-subtract-before-cutting), the estimates (3) there hold with
$$
           \theta_j=13.5-\epsilon(1+j/20),\qquad 0<\epsilon<1/10 .
$$
The corresponding direct source in (6) there has internal factor $W^{-4.5+2\epsilon}$ in place of $W^{-1/5}$. This result concerns the wave corrected from the separated side. It does not give these estimates for the bare ninth lift.

**Proof.** Use the same order of induction. The separated defect at weight $\lambda$ has shell bound $W^{\lambda-14.5}$, sufficient for the new fast and slow estimates. At zero the input charge costs $W^{-14.5}$ and the singlet already agrees through the only allowed free singlet by the [absolute tail](BFSS-Bound-State-Tail.md#theorem-1-absolute-tail-and-sharp-moment). The internal state and square are those of [OpenAI, Theorem 1.1 and Proposition 2.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). In the [successor proof](BFSS-Matched-Breakup.md#2-excluding-the-missing-internal-powers) the test lift error $W^{n-15}$ is strictly better than the required $W^{n-13.5}$. In (5) the separated error at $n+1$ is $W^{n-13.5}$, also strictly better than the candidate. Thus the same Mellin argument applies. The candidate degrees now satisfy
$$
            1\le n\le8,\qquad 2\le l\le10-n .
$$
For the harmonic polynomial $P_l$ in the internal nine-vector the null-cone conclusions are
$$
    P_l(z)=M(z)\widehat\otimes(z\otimes z),\qquad
    D_v M(z)=M(z)D_v\quad(\gamma(z)v=0).
 \tag{1}
$$
The scalar entries of the spectator operator $M$ are polynomial on the cone, of degree $l-2$, by [the normal quadric argument](BFSS-Overlap-Rigidity.md#theorem-2-rigidity-through-four-additional-inverse-powers). The derivative orders refer to the spectator alone.

**Orders five and six.** Through six the order in (1) is at most three. For the separated side the wave before shifting has order at most three and a shift derivative costs three weights. The only possible fourth derivative through six uses three original spectator derivatives at the isolated limit and one shift. Its coefficient there vanishes by [cluster decoupling](BFSS-Nested-Wave.md#1-regularity-of-the-divided-coefficients). For the inner side the only possible excess in [the ninth lift](BFSS-Ninth-Lift.md#theorem-2-simultaneous-cancellation-below-ten) is the center change of weight six. Before conjugation the projected $a_{v,7}$ has order at most three. Indeed the free commutator on the slow correction at six has zero state pairing by the perpendicular normalization (the spectator Clifford action preserves the state line). The compressed defect on the initial state has at most one derivative, and on earlier slow terms adds at most one with weight at least three. A fast term entering without an extra derivative has index at most six and order at most three by the [early fast count (11)](BFSS-Three-Color-Lift.md#4-formal-recursion-with-two-different-complementary-spaces). With an extra derivative it has index at most $9/2$ and order at most two. Right effective products of positive indices obey the bound by addition. Conjugations before seven use corrections of order at most $i-3$ at weight $i$ and center changes of order at most $p-2$ at weight $p$, so products cannot restore order four (the first commutator with the free charge is the eliminated correction). Thus the weight-six change has order at most three as well. The [eight-label lemma](BFSS-Overlap-Rigidity.md#lemma-1-an-intertwiner-for-eight-labels) excludes every candidate through six.

**Weight seven.** Here the degree in $z$ is at most one. Fourier transform in the spectator as in that lemma. The defect in (1) has weight eight below the contact dimension. At real momenta $p',p$ with unequal squared lengths the sixteen signed left-minus-right actions on matrices
$$
             C_v X=D_v(p')X-(-1)^{|X|}XD_v(p)
$$
generate a Clifford algebra with form $(p'^2-p^2)v^tw$. Use the parity conversion of [the many-center proof](BFSS-Many-Center-Division.md#2-mean-momentum-and-the-rank-of-a-skew-matrix) if necessary. After a common scalar rescaling, this is a sum of copies of the ordinary sixteen-generator spin module, in a basis independent of $z$. In each copy the common kernel for $v\in\ker\gamma(z)$ is exactly the same pure line $z\otimes z$ as for the internal factor. Thus a second division on the normal quadric is necessary. Degree below two forces zero. Unequal energies are dense and the transformed coefficients are smooth off zero transfer. The remaining position polynomials are excluded by decay.

**Weight eight.** Here $M$ is constant in $z$. The spaces $\ker\gamma(z)$ span all labels, already using a dual pair of null vectors. Consequently $M$ commutes locally with all spectator charges and with their square. The [decaying Killing tensor argument](BFSS-Many-Center-Division.md#4-integrating-the-equations-without-crossing-a-collision) gives zero without extending through the spectator origin. In all cases vanishing on the cone forces the harmonic polynomial itself to vanish. This exhausts the roots and proves the estimates by the same weighted induction. In the unexpanded source at weight ten the internal exponent is $9-\theta_{10}$, and on the cutoff edge the extra inverse radius gives the same bound. $\square$

### Lemma 2. Crossed constant correction

For the crossed contribution one can take the slow difference at nine of shell size $O(W^{-7/2+\epsilon})$ using the weighted inverse below the first positive root. In fact the bound improves to $O(W^{-9/2+\epsilon})$ for the constant incident pair wave if all charges annihilate its completion.

**Proof.** The first assertion follows from the crossed source $W^{-11/2}$ and [weighted inversion](BFSS-Weighted-Charge.md#theorem-1-exact-exterior-bound-fredholm-criterion-and-index). The crossed wave at nine on the outer line is the isolated separated lift applied to a constant in the near pair, by the cluster limit. Take the [simultaneous constant solution](BFSS-Local-Spectral-Density.md#theorem-1-threshold-expansion-and-simultaneous-constant-solutions) with these data. Its difference from this lifted constant belongs to a weight just above $-9/2$ by the asymptotic quotient, since the constant agrees. Its internal charges cost $W^{-11/2}$ by the separated defect estimate. The only positive root before $9/2$ is $7/2$ and its multipole would have degree one, impossible for a common solution by the first null-line argument above. The weighted argument therefore gives the improved estimate. This completion is available for the crossed sum since exchange makes its constant data admissible. The difference from the normalized inverse solution is a multiple of the state, itself of size $W^{-9/2}$. The same local word proof applies. $\square$

[Finite checks](checks/check_bfss_deep_overlap.py) cover the root and derivative ranges.
