# A uniform heat trace from the absolute Wilson normalization

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the argument, source tracing, independent proof review and checks. Use the actual funded run, hypotheses and notation of [Wilson surface §7](Wilson-surface.md#7-a-growing-interval-for-the-already-fixed-funded-run) and [Wilson surface rates §2](Wilson-surface-rates.md#2-how-large-can-the-interaction-halo-be). Release locators refer to YM at OpenAI-YM-20261028 pin 3456e5e75cf8d4cd558955a5c7638fba2d68f464. As there, D, E and M in source locators stand for PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP, AnalyticNext/CONNECTED_ACTIVITY_JETS_E6 and MergeProof. Write A for AnalyticBridge/VERIFIED_RESET_STEP.

## 1. The estimates

Let $a=a_N$, $L$ the actual physical side, $M=L/a$, $\beta=\beta_{N,p}$ the actual ordinary Wilson coefficient and $T=K/\|K\|$ in the original spatial box. Write $C_n$ for the four-cube of side $n$ in mesh units and $f(C_n)=n^{-4}\log Z(C_n)$, using probability Haar. Every comparison of volumes below uses this **same** $\beta$. Put
$$
 h(u)=1+\log(1+\log\max(1,u)).
$$

**Theorem.** On the already selected run, with constants uniform in $N$ sufficiently large and in $L$,
$$
 \begin{split}
  0&\le f(C_{1/a})-f(C_M)\le C a^4,\\
  0&\le 16\log Z(C_{1/a})-\log Z(C_{2/a})\le C, \\
 \log\operatorname{Tr} T^t
    &\le C\left(\frac{L}{s}\right)^3 h(1/s)^{17},
       \qquad t>0,\quad s=\min(ta,1).
 \end{split}                                                        \tag{1}
$$
In particular the Shannon entropy of the probabilities $p_i=\lambda_i^M/\operatorname{Tr}T^M$ is at most $C L^3$ where $\lambda_i$ are the eigenvalues of $T$. For any bounded physical side the heat traces at every fixed positive physical time are bounded and the thermally relevant energies are tight. Writing $\lambda_i=e^{-aE_i}$ for the nonzero eigenvalues gives
$$
 \log\#\{i:E_i\le E\}
 \le C L^3 + C(LE)^{3/4} h(E)^{17/4},\qquad E\ge0.       \tag{2}
$$
For fixed $L$, $d$ even with $ad$ bounded below, there is a nonnegative Gram sum for the cell with log rank
$$
             O_L\big(1+|\log\epsilon|^{3/4} h(|\log\epsilon|)^{17/4}\big)    \tag{3}
$$
at error $\epsilon$ in trace norm in Perron units, for every $0<\epsilon<1/2$, uniformly on sufficiently fine meshes. The length in any normalized Schatten norm is $O(\epsilon)$. In particular the number of channels at accuracy $a^\sigma$ for fixed $\sigma>0$ grows more slowly than every fixed power of $1/a$. This existence statement uses global spectral data. The construction in [Wilson rank](Wilson-rank.md) has explicit local half integrals.

The issue in [Wilson interfaces §3](Wilson-interfaces.md#3-one-small-defect-suffices-in-four-dimensions) is an **absolute** normalization on different periods. Keep the short terms of the actual large-volume history as a reference on another period. Match the raw integration locally, including the determinant. The reset on the large torus gives two identities, one for exponents and one for packets carrying the exceptional configurations. Transfer the former a link at a time and the latter one support at a time. Only the packet discrepancy needs another integration. The uniform pointwise error in the exponent can be dropped *after* each push by positivity. The shorter period need not divide the longer one.

The distinction between the statements in (1) and the infrared problem matters. A bound by a constant at a bounded physical scale still permits massless modes. We need a sufficiently **small** constant at some such scale, or independent control of the thermally accessible destinations as $L$ increases.

## 2. Choice of periods and prices

Write $b_i=\widehat\beta_i$, $B_i=\lceil(\log b_i)^2\rceil$, $\tau_i=b_i^{-1/2}\exp((\log\log b_i)^2)$, $\ell_i=a_i/a_{i+1}$, $n_i=L/a_i$. In a step $i+1\to i$ put $x=b_i$, $b=b_{i+1}$, $\ell=\ell_i$. Then $x\sim b$, $\ell\to\infty$, $\ell\le\log x$, $b_i$ is affine in $\log(1/a_i)$ with positive slope and the coupling in each actual representation is in $[b_i/2,2b_i]$. Take any integer $q_j\le n_j$ and put $q_{i+1}=\ell_i q_i$ for $j\le i<N$. We prove, with a sufficiently large absolute constant $K_0$, whenever $j$ is sufficiently deep and $q_i\ge K_0(\log b_i)^3$ throughout this range,
$$
 \big|\log Z(C_{q_N}) - q_j^4 v_j\big| \le C q_j^4\log b_j.           \tag{4}
$$
Here $v_j$ is the vacuum coefficient of the **large** history at $j$. No bound on it is required. The case $q_j=n_j$ is included. Constants may depend on the funded run and group.

Use the same support measure $m_i(X)=\operatorname{coverNumber}(B_i,X)$ as in Wilson surface. A Hit norm at $u$ for a list on supports $X$ means
$$
 \sup_z \sum_{\text{terms with }z\in X}
            e^{u m_i(X)}\|\text{term}\|_\infty .
$$
All terms below are gauge invariant, measurable and use only the links in their support and the final flags there, in the sense of RG/Masks. We use additive terms in a log and gas terms with a specified nonempty inventory $J\subset X$ vanishing unless $X\cap\mathrm{flags}=J$. The gas sums products on disjoint supports with inventories covering all flags. A gas can always be added by support and inventory before comparison, since no two terms on the same support can occur in a product. Include all eligibility indicators in the functions. A rooted estimate implies Hit on losing one unit of exponent with loss $O((1+B_i)^4)$ as in Wilson surface §2. We shall also use $|X|\le V_i m_i(X)$, $\operatorname{diam}X\le(2B_i+1)m_i(X)$ with $V_i=(2B_i+1)^4$.

Here are the consequences of the actual receipts needed for one step. They are independent of the periods.

* Use the Spring for the actual two representations with its original parameters as in [Wilson surface §4](Wilson-surface.md#4-an-unrestricted-marked-step), paragraph on coordinates, and D/Mallow/Pediment. Retain the original Cash target $Q$, register, order, canonical $\chi$ and all numerical witnesses for the step including Bikes, foam, and the nonnegative auxiliary bound in M/Garden.field. All original support exponents are 100. The original earning exponent $a_*$ is at least 103, $Q.\mathrm{relative}=\rho\ge103$, $0<\varepsilon_0=Q.\varepsilon<25$ and $g_0=Q.\mathrm{goal}>b^{-1/2}$. By Wilson surface rates (2), $F=\mathrm{preCost}(Q.\mathrm{halo}+5)\le(\log\ell)/102$. In particular all fixed enlargements by $O((Q.\mathrm{halo}+1)B_i)$ fit in $o(q_i)$. The last comparison holds even at the smallest allowed $q_i$. We need only the original numerical prices. Bikes gives $P_Q=\mathrm{pledgeQ}\le1/2$, $h=\mathrm{sailUp}\le1/2$, $10 P_A=10\mathrm{pledgeA}\le P_Q$. The marked gas bound $2 e^{-Q.\mathrm{mark}}P_Q$ is smaller than every power of $b^{-1}$ by Wilson surface rates (3).
* For arbitrary periods $c=q_i,f=q_{i+1}$ take exactly D/Pane/Rooms.panel and orchestra. These use the original ratio, patch, kernel, towers, paths, clips and all the original coefficients. There is a Cash for **any** fine representation with the same path, clip, budget and in-band coupling as the actual one and with the same Lawful bounds as the actual Intake. Indeed D/Pane/Rooms.accepts needs only $100(1+B_i)\le c$, the exact ratio and $i<N$. Its ovation uses the all-period Sworn field from the original pledge, as in D/Roof/Moment.patrons. Use E/Intake with the unchanged numerical fields from the original step and the new Lawful proof. In the last line of D/Pane/Rooms.affords insert this representation and Intake in place of virgin and ingots. Use the original numerical payment from A.B.valid.pays and $T'$ in that call. The quantifiers over both periods and arbitrary representations with Intake are those of E/IssuePlan.Target.Ledgered and Planning.Purchase.consumes. Letter caps may change. They only enter the estimates, independently on each period. This uses a raw integral calculation on the smaller period. The entire shooting trajectory stays on the larger one. The kernels preserve integrals by RG/Block.isKernel and RG/Push.push_integral with the same branch condition. Bounded exponents and absolutely summable gas prices on each finite torus give integrability, including for the finite changes below.
* An unmarked Cash yields the following raw log and gas representation of the pushed density, before any reset,
$$
  e^{S(U)}\operatorname{Gas}(H)(U),\qquad
 S(U)=w\,c^4-\beta_{\rm in}\,\mathrm{averaged}\sum\mathrm{baseTerm}_{\rm down}
            +\sum_\alpha l_\alpha(U).                             \tag{5}
$$
Here $w=\mathrm{weighty}$ from D/Song/Embassy, $l$ are trainedPool, and $H$ are smilesPool with nonempty inventory, supported on bookFoot and library respectively. These are the zero-mark case of M/Steps.assembled and M/Lakes.muted, with the organization into disjoint gas packets in M/Steps.scored or D/Cadre/Juveniles. Use zero slots and, in scored, the identity Match.Alliance on this Cash at the coarse budget with threshold $\mathrm{temp}(x)$. The same conclusion for the prefactor is D/Song/Embassy.grants. Both lists have bounded Hit at 103 and $H$ has Hit smaller than every negative power of $b$ by M/Dreams.lucent and bright, with the numerical bounds above.

## 3. Restriction and short lists

Fix $q=q_i\le n=n_i$. Transplant a translation invariant list on supports of diameter $<q/10$ by identifying each such support on the smaller torus with one on the larger torus. Lift the support about any one of its points, using the short signed coordinate differences, and reduce on the other torus about any chosen point. Differences between lifted points have size $<q/5$ and are therefore the centered differences on both tori. All choices give the same lifted set up to translation. At a given small support use the **whole multiset** of functions on a single corresponding large support. They depend only on the links and flags there. The same method works with roots, signs, extra tests and inventories. List translations are permutations as in RG/Activities.Moves, so coherence of the choice of permutations across distinct charts is unnecessary. For all short supports through one point, choose a common lift of that point. This gives a bijection with the short supports through that lift. Thus both Hit bounds and additive sums per site on the identity configuration transfer exactly. For the latter sum divide each term equally among its sites and sum at the chosen point.

For such a support the two cover numbers agree. Place its lift in a centered coordinate box of radius at most $q/10$. In each coordinate the interval embeds isometrically in both circles. From either circle there is a nonexpanding retraction to that interval, obtained by returning from one end to the other with steps of length one or zero along the complementary interval. Compose these maps coordinatewise and include in the other torus. The image of a connected union of native balls is connected, each image ball lies in the ball at its mapped center and every new ball contains its mapped center. This gives a connected cover at no greater cost, in either direction. Here the metric is the maximum of the circular coordinate distances.

Define the reference $R_i^\circ$ on $q_i$ by taking the same $v_i,\beta_i,p_i$, path and clip as the actual $R_i$. Transplant precisely its regular and forced labels of diameter less than $q_i/50$. Null labels may always be omitted or padded, including countably many invariant families of zero rows for every regular address and every forced pair with trivial extra test. This reference has the same Lawful bounds for the following reasons.

* For short supports every configuration on the inspected neighborhood extends in either direction by filling links outside that neighborhood arbitrarily. For regular functions use the original cylindrical representative. All the local germs including those on equality follow under the link projection, with directions matched on the support and zero elsewhere. The direction costs at the root agree. Affine directions match on this chart by keeping the affine coefficients relative to the root. Both charts are nonwrapping in the strict sense of Lattice/Support. The restricted increment maps are linear in the directions before taking group exponentials, so the derivative and iterated derivative identities transfer by composition. This preserves the per-label vanishing Hessian of RG/Activities.RegularFamily. For forced terms use both the payload and its extra test on the extended configuration. UsesFinal, eligibility and gauge invariance transfer by matching the flags on the support and extending the gauge. Signed translations and their inverse lift on these neighborhoods, giving the required permutation of families.
* For the regular root bound use the original labels at any lift of that root, and for the forced Hit bound those through any lift of the queried point. The bounds can be taken intrinsic to the local functions, by using the least supBounds or supremum on each address. Hence there is no choice of prices across the orbit. The path bounds are independent of period.

We use the following short matching property of (5). At a step computed from $R_{i+1}$ and $R_{i+1}^\circ$, the lists $l,H$ on supports of diameter $<q_i/500$ agree by transplantation. Also
$$
                           |w^\circ-w|\le C e^{-c_1 q_i/B_i}.       \tag{6}
$$
The details are in [Local integrals, §§1–3](Wilson-charts.md#1-matching-the-raw-lists-on-two-periods). In particular the principal windows used by E/Shutter agree as whole matrices, so the joint Gaussian marginal in the inner chart agrees. The itinerary factors use only these local calculations about the **listed** bonds. A long unlisted inverse would break this argument. [The flat determinant](Wilson-charts.md#4-the-flat-determinant) uses E/Incidence.longA and the decomposition in E/Acquiesce.fueled. The second summand in E/Depot.fuel is exactly the individual flat $\mathrm{ArmA}/2$ in farLog. E/Issue.Invoices.vapors and E/Weights.Sales pay for it in absolute value **before** exponentiation, with Hit exponent $\rho$ on the roadway and a nonnegative extra charge. Hence the sum per coarse site for itineraries of diameter $\ge q/500$ is at most $g_0\exp(-c_1 q/B_i)$ on each torus. This proves (6).

**Transferring an additive identity.** Suppose a sum of terms on the $n$-torus vanishes for every configuration. Include a per-site scalar. On both periods split the respective sums into corresponding short terms and arbitrary remainders. Suppose the short terms through any link, including all those whose flag tests can read it, jointly read only the chart of radius $q/8$ around that link. Suppose also that each remainder has absolute value per site at identity at most $\eta$ (total absolute value divided by volume) and changes by at most $\eta$ when changing any single link. Allow a scalar discrepancy of at most $\eta$ per site. Then the sum $D_q$ on the smaller torus satisfies
$$
                    \sup_U |D_q(U)|\le 11q^4\eta.                  \tag{7}
$$
At the identity use the transferred short sum per site, with an error of at most $3\eta$. For a change at one link, extend its chart to a large configuration by arbitrary filling and make the same change there. All affected short terms match. Their total change on the large torus is the negative of the change in its remainder. Consequently the change in $D_q$ has absolute value at most $2\eta$. Change the $4q^4$ links in succession. This argument works even with discontinuous eligibility indicators and even if the scalar itself is arbitrarily large.

## 4. Finite changes on an unfitted period

Write $\mathcal D_f(H)$ for decoration of gas $H$ by a list of additive terms $f$ vanishing on their own healthy sets. Expand the product of $1+(e^f-1)$ and form connected components by intersection of supports of old packets and selected factors. Each component must contain old packets, which are disjoint among themselves. Use the union support and union inventory and require equality of that inventory with the flags in the union. This gives precisely
$$
       \operatorname{Gas}(\mathcal D_f(H))
                 =e^{\sum f}\operatorname{Gas}(H).                \tag{8}
$$
Indeed a selected nonzero factor must see a flag, already covered by some packet. This is the operation in Ovens/Coffee.reach, contains and solid. Multiplicities with the same support may be combined in the log before decoration. All nonempty selections there touch one another and their product sum is $e^{\sum f}-1$. Similarly, combining old gas terms by support and inventory does not change the result on any output support and inventory.

Here is a useful estimate for this operation. Let $B=B_i$, $V=(2B+1)^4$. If the combined Hit of $H$ and the factors $e^f-1$ is at most $3/V$ at exponent $u\ge4$, decoration has Hit at most $3/V$ at $u-4$. The same bound holds with the actual smaller input price replacing $3/V$. For the proof bound the connected families through a site by rooted trees with root through that site. Use the price $e^{(u-4)m(X)}$ on each vertex. Discard all restrictions except parent-child intersection in the tree upper bound, allowing repetitions and using the exponential generating weights $1/d!$ for ordered lists of $d$ children. This majorizes distinct unordered families since a rooted spanning tree for each has all the child orderings. With descendant sums at most $3/V$ per site, the children at $X$ cost at most $e^{3|X|/V}\le e^{3m(X)}$. Induction on depth proves the estimate, since a connected union has cover number bounded by the sum. If a changed sublist has Hit $\delta\le 1/V$ at $u$, and the unchanged and changed prices together fit with the changed price increased to $1/V$, the output difference costs at most $3\delta$ at $u-4$. Expand the difference with at least one changed vertex, assigning each such vertex the increased price. This applies as well to an additive signed change of gas activities. All expansions converge absolutely on finite tori. The same estimates apply to transplanted short lists and matching of coefficients holds on any union smaller than all the retained thresholds.

We maintain a nonnegative density on the smaller period in the form
$$
   F_i=\exp\big((R_i^\circ).\mathrm{exponent}\big)
                 \operatorname{Gas}(H_i^\circ+k_i),                \tag{9}
$$
where $H_i^\circ$ is the gas of the reference and the Hit of the signed list $k_i$ at 91 is at most $d_i$. Combine all changes with the same support and inventory. This makes the correction a finite list. Its entries are gauge invariant, measurable, use the links and final flags on the support and vanish unless the inventory equals the flags there. Individual packet signs are unrestricted. We will track a two-sided multiplicative error on the **whole** density after taking each integral.

**One raw push.** Assume $d=d_{i+1}\le b^{-10}$. The output has form
$$
                \exp(S^\circ+\sum g')\operatorname{Gas}(H^\circ+k')
$$
with $S^\circ,H^\circ$ of (5) and combined Hit of $g',k'$ at 103 at most $C b d$. This uses ordinary finite changes in the raw expansion, including on the compulsory gas. Here are details.

Put each gas change on a separate zero row with the same support and inventory and trivial extra test. These are legal Lotus.Leafs by D/Lotus/Postcards. The corrected gas with changes multiplied by $z$, times the old exponential, equals M/Palette.buy with all slot arguments $z$. Indeed the slot badges are distinct, so every subset of slots is a ticket. Expanding the product on each admissible set of rows gives exactly M/Team.bill with every selected gas row occupied, as in M/Flax. We need this identity at $z=1,0$.

For $d>0$ give the slots the common price $\lambda=b^{-1}/d$. We prove M/Palette.Plot for the small-torus Cash by **repeating** the proof of M/Permit.deck. Its stated input exponent is 96. In the proof use $P'=\mathrm{Site}(f)$, $X'=\mathrm{id}$, the singleton of any chosen root of each correction support for $A$, occupancy $\ell^4$, and the root bound at 91 in place of the hypothesis hQ. Indeed the birth estimate of M/Permit.birthCost gives
$$
   (\rho+1)m_i(\mathrm{birth})+2\varepsilon_0 m_{i+1}(X)
     \le(\rho+1)F+\tfrac{13}4\varepsilon_0 m_{i+1}(X)
     \le(\rho+1)F+82m_{i+1}(X).
$$
Here sparkExp identifies the charged size with the input cover number and $13\varepsilon_0/4<81.25<91$. This gives the same intermediate rooted birth bound hV. The displacement estimate uses just the actual foam inequality and $B_{i+1}\le2B_i$. Choose any site of each support as root, collect at most $\ell^4$ child roots under each parent and convert to Hit by losing the unit of birth exponent. As in [Wilson surface rates §3](Wilson-surface-rates.md#3-a-smaller-cost-for-nonlinear-terms-on-the-fixed-run), the ratio to the ribbon is at most
$$
   C (1+B_i)^4\ell^4 e^F\lambda d/g_0=o(1).
$$
The factor $\exp(\rho F)$ cancels against the ribbon even for unbounded $\rho$. The rest of the calculation, from Extra.Multi.root_hit and the aggregation by badge onward, is unchanged.

Apply M/Steps.assembled with all slots, first at argument $1/\lambda$ and then at zero. The slot prices in ways give precisely the desired $z=1,0$. The log and gas terms are the individual M/Dreams.song and fete. By M/Lakes.springs, color_spin and the products defining trainedMill and smilesMill, they satisfy the stated support, invariance and flag requirements. M/Dreams.fair, fairs, lucent and bright give Paid caps of bounded Hit at 103 by §2. A Paid cap $c$ bounds the difference of its function between these arguments by $2c/\lambda$. In fact M/Switch.Models.current expresses its value at $t\in[0,1]$ and the full set as the sum of $t^{|I|}g_I(t)$ with a sum of uniform majorants $\le c$. For the empty subset alone the function is constant in $t$ here, by ways with every slot zero. Thus $g_\varnothing(t)$ equals the value at zero, so even $c/\lambda$ suffices. The prefactor has not changed. This proves the raw assertion, including summability of individual differences, with no use of a derivative limit or of fitted slots on a smaller shooting trajectory. For $d=0$ it is immediate.

## 5. Descending the two gas decorations

At each step of the **large** run, let $S,H$ denote (5), $T_0$ the exponent in its actual output representation, and $H_0$ its forced list. There are two lists $f_1,f_2$ vanishing off their own unhealthy sets such that
$$
    S=T_0+\sum f_1+\sum f_2,\qquad
    H_0=\mathcal D_{f_2}(\mathcal D_{f_1}(H)).                     \tag{10}
$$
The second equality is by support and inventory, including all indicators. Each list $e^{f_\nu}-1$ has Hit $\le1/V_i$ at 101. The lists have translation permutations. We spell out the identities, since equality of two evaluated densities, with possible zeros in the gas, would not establish (10).

* D/Song/Embassy.forward identifies the actual raw log with the exponent of earlyValue, including $-\gamma\,\mathrm{receipt}$. Use the additive equality hL and grants in that proof before exponentiation. The positive $\mathrm{homesteadPool}$ has log equal to the sum of trainedPool. The forced list is that of fullSong by D/Cadre/Juveniles and the bijection gate, preserving support and inventory. D/Beam/Docket.travels changes no support or gas function.
* In D/Rain/Glazing.sprint follow D/Marlin/Foam.carries. The first $f_1$ consists of the logarithm rows of graft in D/Rain/Innings, namely the signed averaged negative terms of D/Marlin/Bison. In carries use the two additive sums he and hg and the equality hA including the scalar shift by the per-site $x$ there. Explicitly the regular sums satisfy $A_{\rm old}-A_{\rm new}-n_i^4x=-\sum f_1$, and the vacuum coefficient decreases by $x$. With the minus sign on the regular sum in Rep.exponent the old log is the new early log plus $\sum f_1$. The forced rows before decoration are identical by hf. D/Marlin/Pylon.pluck and poursP apply exactly (8), with no collapse of distinct nonzero labels except for a bijective numbering.
* Use A/Evaluation.exponent with the original input coupling and the same $\gamma$, then D/Mallow/Pediment.Spring.owns. The second $f_2$ consists of the logarithm rows of branch. The exponent identity includes the vacuum shift and the new path coefficient. A/Trays.fill keeps the forced list until Progress/DIRECTED_RECIPE/Batch.finish decorates it and readdresses. Use Ingredients.unshifted there for the unchanged regular sum. Progress/DIRECTED_RECIPE/Pellets.lift_fused preserves the gated numerical payload, support and inventory term by term and gives zero off the image. The bare predicates on widened addresses need not themselves agree.
* Use the two Ingredients receipts in D/Rain/Innings and A/Evaluation.actual. For the second take the actual Spring.core and the first component of the machine’s passes, then apply A/Investor.Local.renew as in D/Graces/Eagles.Nest.samples. These give the claims on each list by Ovens/Coffee.Digests and Buys. The price is at support exponent plus one with $V_i\gamma_{\rm price}\le1$. The first uses Marlin.raiser which only increases the exponent. In particular the individual $e^{f_\nu}-1$ have absolute value $\le e^{-101}$ on nonempty supports, so $|f_\nu|\le 2|e^{f_\nu}-1|$. Empty supports give zero.

**The scalar comparison.** Take the transplants $\bar f_\nu$ at diameter $<q_i/500$ and write
$$
  D_q=S^\circ-(R_i^\circ).\mathrm{exponent}-\sum\bar f_1-\sum\bar f_2 .
$$
We claim $\|D_q\|_\infty\le Cq_i^4 e^{-c_4 q_i/B_i}$. Use the first identity in (10) as the vanishing sum in (7), with its displayed signs. Split both lists of raw logs and all regular and decoration terms at diameter $q_i/500$. The short terms agree by §3, and the per-site scalar difference is bounded by (6). For long terms, use the slack between the Hit bounds at 103, 101 or (after conversion of the rooted regular bound) 99 and exponent zero. Their absolute sum per site and their total oscillation under a change of one link are at most $C(1+B_i)^4 e^{-c q_i/B_i}$. Indeed only the support and its incident plaquettes are read. A change in a given link can affect only terms through a bounded list of sites. The estimate applies to each period separately, including the regular terms retained between $q_i/500$ and $q_i/50$ on the smaller period.

For the base and atom actions in (5) and (10) use the same cover paths on the two periods. D/Rain/Innings uses the down path bound of the actual step at $i$, the one from A.B.support.cap. For both path data put $\sigma$ for the width and $C_i$ for the row and higher-atom budget. RG/History.Calendar.Fits.logCost at $i-1$ gives
$$
           C_i+\sigma^{-1}+\mathrm{clip.relaxation}
                       \le (\log b_i)^{o(1)}.
$$
The loop budget is at most $2\exp((\log\log b_i)^2)=b_i^{o(1)}$. A kept test only reads faces within $B_i$ for sufficiently deep $i$, since $\tau_i\exp(B_i/\mathrm{clip.relaxation})>2$. Keep the clipped direct terms and expand the row square into ordered pairs. Keep pairs of total length $<q_i/1000$ and atoms of total length $<q_i/1000$, at each placement. Their reads, including flags, lie within $q_i/1000+B_i+4$ of that placement, so all short terms through any one read fit the chart of (7). Bound the remaining pairs by absolute row coefficients times four, and the remaining degree-$k$ atoms by magnitude times $2^k$, using RG/PathActions.Slot.eval_norm. A specified link can be read for at most $C(1+B_i+r)^4$ placements at total length $r$. Thus both required bounds for the path remainders are at most
$$
 C b_i^{1+o(1)}\sup_{r\ge q_i/1000}(1+B_i+r)^4 e^{-\sigma r}
                    \le C e^{-c q_i/B_i}.
$$
Here $\sigma B_i\to\infty$ and $q_i\gtrsim B_i\log b_i$. All polynomial losses above fit by decreasing the constant in the exponential. This proves the claim by (7). In particular there is no need to identify the solution of a reset on two periods.

Apply the two decorations to $H^\circ+k'$ from §4. With $k'=0$ the result agrees with $H_i^\circ$ on every support of diameter $<q_i/500$. Indeed the union rule forces every constituent support to be short, so §3 and the lifted lists in (10) identify every factor and every intersection and inventory condition. The identities are unaffected by changes of numbering or by prior addition at the same support and inventory. Bound the first decoration at 97 from 101 and the second at 93 from 97 by the tree bound of §4. The first uses price $\le(1+o(1))/V_i$ including unperturbed $H^\circ$, the second $\le(2+o(1))/V_i$. Thus the unmatched remainder has Hit at 91 bounded by $C e^{-c_5 q_i/B_i}$, using also the original forced bound at 100. The change due to $k'$ costs $O(b d_{i+1})$ in Hit at 93, by the same argument increasing each changed price to $1/(2V_i)$ instead of $1/V_i$, with factor six in place of three. Both stages fit within $3/V_i$.

The actual push of $F_{i+1}$ consequently equals
$$
          e^{D_q+\sum g'} F_i,\qquad
  \begin{cases}
      d_i\le C b_{i+1}d_{i+1}+C e^{-c_6 q_i/B_i},\\
      \|D_q+\sum g'\|_\infty\le q_i^4(C b_{i+1}d_{i+1}+C e^{-c_6 q_i/B_i}).
  \end{cases}                                                     \tag{11}
$$
Here $k_i$ is the decorated gas difference just bounded. We have decreased $c_6$ as needed. The first factor is strictly positive, so $F_i$ is nonnegative whenever $F_{i+1}$ is. Dropping this factor charges at most the second bound to the log integral. This handles zeros without ever dividing by a gas.

## 6. Startup, induction and absolute normalization

At $i=N$ use the ordinary Wilson density on $C_{q_N}$ at the actual coefficient. The startup dictionary of [Wilson surface §3](Wilson-surface.md#3-initial-scale) has the same path and regular terms on both sides, including the elementary plaquette rows. They fit in the short part. Its gas is the exact compulsory inventory gas there, with a connected set of flagged sites $J$, support the union of the $2B_N$ pads and price $\exp(-\beta\,\mathrm{charge}(J))$ on admission. On any period use Extra/WILSON_STARTUP/Gas.Start.evaluates, Ownership and Packets.charge_sum under the same scalar Decent conditions. The startup decoration has zero logarithm. A nonzero connected packet therefore consists of one old row, since two selected old rows would be disjoint. Label widening preserves its gated payload and inventory. Each configuration partitions its flags into the components for intersection of pads, and these are precisely the admissible disjoint inventories with nonzero packets. The signed-frame dues split the ordinary action exactly. The conditions on the clip, threshold and radius are those of the original startup. These formulas use only local pads and flags, with the kept test local by the same Decent bound, so short terms match exactly. The startup Hit bound at 100 on the smaller period follows directly as well. With $h=|J|$, a packet cost is at most $e^{-c\beta\tau_N^2 h}$, the pads have connected cover cost $O(h)$ and the number through a specified site is at most $(1+B_N)^{C h}$ by traversing a tree of steps at most $4B_N$. Since $\beta\tau_N^2\gtrsim\exp(2(\log\log b_N)^2)$ the resulting sum is bounded. Thus (9) holds with $d_N\le C e^{-c_6 q_N/B_N}$ from the discarded long packets, after weakening $c_6$ if necessary.

Now $q_{i+1}/B_{i+1}\ge(\ell_i/2)q_i/B_i$. Take $0<c_7<c_6$ and choose $K_0$ sufficiently large that $e^{-c_7 q_i/B_i}\le b_i^{-12}$ over the range. Both the bound $d_i\le e^{-c_7 q_i/B_i}$ and the same bound on the second line of (11) divided by $q_i^4$ follow by downward induction on a sufficiently deep tail. For $r_i=q_i/B_i$ the ratio to the claimed bound costs at most $Cb_{i+1}\exp[-c_7(\ell_i/2-1)r_i]+C\exp[-(c_6-c_7)r_i]$. The initial constant is absorbed by the same slack. Put $Z_i=\int F_i$. By mass preservation and (11),
$$
 \left|\log Z(C_{q_N})-\log Z_j\right|
       \le \sum_{i=j}^{N-1} q_i^4 e^{-c_7 r_i}
       \le C e^{-c_8 r_j}
$$
for some $c_8>0$. Indeed $B_i\le C r_i^2$ and $r_{i+1}\ge 2r_i$ eventually. Integrals are strictly positive by (11) starting from the positive Wilson integral.

We estimate that integral at level $j$. Put $b=b_j$ temporarily, $q=q_j$. By RG/History.Calendar.Fits.logCost, the stage path budget $C_j\le(\log b)^{O(1)}$ on the tail. Indeed use the preceding step, where the logarithm of the sum including this budget is bounded by the log of the preceding ratio divided by the squared stage. The loop budget is at most $2\exp((\log\log b)^2)=b^{o(1)}$. The principal base terms in RG/PathActions are nonnegative. For any masked atom of degree $k=2,3,4$, all its curvature factors on admission have norm $\le\tau_j$ since its stencil contains the plaquettes. Hence the other terms of the action per site are bounded in absolute value by
$$
       C\big( b C_j(\tau_j^3+\tau_j^4) + b^{o(1)}\tau_j^2\big)=o(1).
$$
The regular sum and absolute gas contribute at most $e^{C q^4}$ to the upper bound, the last by dropping exclusion and using the Hit price. Thus $Z_j\le e^{(v_j+C)q^4}$.

For the lower bound take every link within a ball of radius $b^{-1}$ about identity. This set has probability at least $e^{-C q^4\log b}$ by the fixed Lie chart. The gas is exactly one there, including all its changes. The direct coefficient is at most one by the diagonal metric identity RG/PathActions.metric_zero, and the full row norm is at most $C C_j b^{-1}$ by the plaquette estimate and unitarity of transport, even for long paths. The base terms thus cost $O((1+C_j^2)/b)$ per site after multiplication by the coupling. Positivity outside this event and the other bounds above prove (4).

## 7. Thermal traces and state counts

Apply (4) with $q_j=1/a_j$ and $q_j=n_j$ at one sufficiently large fixed $j$, using the original schedule with integer reciprocal spacings, $4\mid L$ and integer block ratios. Both have $q_i\ge1/a_i$ so the size condition holds uniformly. After dividing by $q_N^4$ the same scalar term $(a_N/a_j)^4 v_j$ cancels. This proves the upper bound for the first line of (1). Nonnegativity and the second line follow from pressure monotonicity in [Wilson interfaces §2](Wilson-interfaces.md#2-a-closed-test-of-transmission), since $2/a\le M$. The estimate controls the absolute two-cube defect at the **original** bare coefficient. Its constant need not be small.

For $4\le u\le M/2$ and $t\ge u$, the same argument gives
$$
          \log\operatorname{Tr}T^t
             \le 2u M^3\big(f(C_u)-f(C_M)\big).                   \tag{12}
$$

Indeed compare time sides $u,2u$ with the three actual transverse sides, using the maximal-weight bound there. At $u=1/a$ this proves the desired estimate for $ta\ge1$. For integer $t$ with $s=ta<1$ take $j$ minimal beyond a fixed deep starting index such that
$$
                   s/a_j\ge 2K_0(\log b_j)^3 ,
$$
allowing $j>N$. Put $q_j=\lfloor s/a_j\rfloor$, $H=h(1/s)$. The size condition persists since $\ell_i\to\infty$ and $b_{i+1}/b_i\to1$. Then
$$
         q_j\le C(1+\log b_j)^4,\qquad 1+\log b_j\le C H .
$$
Indeed the overshoot is at most the ratio $\ell_{j-1}\le\log b_{j-1}$ with a fixed initial exception. Also $b_j$ is affine in $\log(1/s)+\log(s/a_j)$, and the second summand is $O(1+\log(1+\log b_j))$, which can be absorbed. For $j\le N$ we have $t/2\le u=q_N\le t<M/2$. Subtract (4) for these $q_i$ and for $n_i$ at the same $j$, and use (12) to obtain
$$
 \log\operatorname{Tr}T^t\le C (M/u)^3 q_j^4\log b_j
                          \le C (L/s)^3 H^{17}.
$$
For $N<j$ use the direct bound $\log\operatorname{Tr}T\le C M^3(1+\log b_N)$. Indeed the unnormalized transfer trace is bounded above by one from its kernel with probability Haar and nonnegative deficit. Testing its operator norm on normalized indicators of all spatial links within distance $b_N^{-1}$ of identity, restricting temporal links in the integral to the same ball, gives the lower bound $e^{-C M^3(1+\log b_N)}$. The positive continuous kernel has trace given by the diagonal integral. Now $t=s/a_N<2K_0(\log b_N)^3$ by minimality, so $M=tL/s\le C (L/s) H^3$, so the claimed estimate holds in this case too. This proves (1) for integer times.

For real $t\ge1$ use $\lfloor t\rfloor\ge t/2$ and trace monotonicity in Perron units. To include $0<t<1$, write $K$ as in [Wilson bridge §2](Wilson-bridge-gap.md#2-why-the-experiment-controls-all-transfer-eigenvalues), a product of contractions and the tensor product of $3M^3$ copies of one-link Wilson convolution $C_\beta$. The contractions are half spatial weights and a gauge projection. Thus $s_j(K)\le s_j(C_\beta^{\otimes 3M^3})$. For the one-link kernel $e^{-\beta G.\mathrm{price}(UV^{-1})}$, truncating the exponential at degree $k$ gives a polynomial in the finitely many real matrix coordinates of $U$ of degree $O(k)$, hence an operator of rank $\le C(k+1)^C$. For $k\ge C_1(1+\beta)$ the uniform error is at most $e^{-k}$ by the real Taylor remainder on the nonpositive axis and boundedness of the deficit. Since $\|C_\beta\|\le1$, summing successive singular-value blocks gives
$$
   \sum_j s_j(C_\beta)^t \le C(1+\beta)^C+C\sum_{k\ge1}(k+2)^C e^{-kt}
                            \le C(1+\beta+1/t)^{C'} .
$$
The lower bound on $\|K\|$ just proved yields $\log\operatorname{Tr}T^t\le C M^3(1+\log b_N+|\log t|)$. Since $t^3|\log t|$ is bounded and $1+\log b_N\le C h(1/(ta))$, this proves all of (1).

Shannon entropy is bounded by the order-$1/2$ Rényi entropy $2\log\operatorname{Tr}T^{M/2}-\log\operatorname{Tr}T^M$. For (2) one has
$$
       \log\#\{i:E_i\le E\}\le at E+\log\operatorname{Tr}T^t .
$$
For $E>0$ choose $t=s_*/a$ with $s_*=\min(1,(L^3/E)^{1/4} h(E)^{17/4})$. Here $h(1/s_*)\le C h(E)$. If $s_*=1$, then $E\le(LE)^{3/4}h(E)^{17/4}$. Substitution proves (2), with the zero case immediate from (1).

## 8. Positive channels from exact cubature on a spectral subspace

Let $W=T^d$ for even $d$ as in §1 and put $f_x(y)=T^{d/2}(y,x)$. These are continuous nonnegative functions in the original frame and $W=\int f_x\otimes f_x\,dx$. Write $P$ for the projection to energies $\le E$ of rank $m$. Apply positive cubature on the compact space of middle configurations, matching all real entries of $(P f_x)\otimes(P f_x)$ in a real orthonormal basis and also $\|f_x\|_2^2$. The functions are continuous. By the convex hull theorem at most $m(m+1)/2+2$ points suffice. This gives $W_*$ as a positively weighted Gram sum of the same half-cell functions with
$$
        P W_* P=P W P,\qquad \operatorname{Tr}W_*=\operatorname{Tr}W .
$$
By (1) $\operatorname{Tr}W\le A$ and $\delta=\operatorname{Tr}((1-P)W)\le A e^{-ad E/2}$ for a constant $A$ depending on $L$ and the fixed lower bound on $ad$. Both inequalities use $\operatorname{Tr}T^{d/2}\le A$. The complementary trace for $W_*$ is the same. Its off-diagonal block has trace norm at most $\sqrt{A\delta}$ by Hilbert–Schmidt Cauchy–Schwarz on the two square-root factors. The off-diagonal block of $W$ is zero. Thus
$$
       \|W-W_*\|_1\le2\delta+2\sqrt{A\delta}.
$$
Choose $E=O_L(1+|\log\epsilon|)$ sufficiently large. This proves (3). For the line segment between the two cells, all Schatten norms are at least $1-\epsilon$ since $\|T^d\|=1$. Differentiating the normalized segment, or using the norm triangle inequality on partitions, gives length at most $2\epsilon/(1-\epsilon)$ in each of these norms. Multiplication by $\|K\|^d$ restores the original units.

One may use a central subcell of any fixed positive physical width and leave the rest of the cell unchanged, by multiplying on both sides by identical powers of $T$. The same error bounds follow by contractivity. This gives a literal replacement within a physical slab.

The outstanding infrared issue is the size of the finite pressure defect or the number of thermally accessible states as $L$ grows. In particular (1) leaves open the $1/1024$ smallness in Wilson interfaces §3 and a polynomial state count in $L$.

## 9. Proof locations in the Wilson release

**Periods, prices and integrals**

[`Lattice/Scale:28`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28) · [`RG/History:79`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L79) · [`RG/History:213`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L213) · [`D/Pane/Rooms:34`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Pane/Rooms.lean#L34) · [`D/Roof/Moment:55`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Roof/Moment.lean#L55) · [`E/IssuePlan:47`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/AnalyticNext/CONNECTED_ACTIVITY_JETS_E6/IssuePlan.lean#L47) · [`E/IssuePlan:89`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/AnalyticNext/CONNECTED_ACTIVITY_JETS_E6/IssuePlan.lean#L89) · [`RG/Push:37`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Push.lean#L37) · [`M/Garden:62`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Garden.lean#L62) · [`D/Daisy/Corral:64`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Daisy/Corral.lean#L64)

**Transfer and perturbation of supported functions**

[`RG/Activities:62`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Activities.lean#L62) · [`RG/Masks:84`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Masks.lean#L84) · [`RG/Masks:164`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Masks.lean#L164) · [`RG/PathActions:173`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean#L173) · [`D/Lotus/Postcards:55`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Lotus/Postcards.lean#L55) · [`M/Permit:24`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Permit.lean#L24) · [`M/Team:51`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Team.lean#L51) · [`M/Palette:46`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Palette.lean#L46) · [`M/Steps:51`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Steps.lean#L51) · [`M/Steps:100`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Steps.lean#L100) · [`M/Lakes:42`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Lakes.lean#L42) · [`M/Dreams:37`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Dreams.lean#L37) · [`M/Dreams:66`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Dreams.lean#L66) · [`M/Switch:46`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Switch.lean#L46)

**Exponents, packets and the two reset identities**

[`D/Song/Embassy:74`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Song/Embassy.lean#L74) · [`D/Cadre/Juveniles:51`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Cadre/Juveniles.lean#L51) · [`D/Beam/Docket:53`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Beam/Docket.lean#L53) · [`D/Rain/Glazing:85`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Rain/Glazing.lean#L85) · [`D/Marlin/Foam:37`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Marlin/Foam.lean#L37) · [`D/Marlin/Bison:30`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Marlin/Bison.lean#L30) · [`D/Marlin/Pylon:21`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Marlin/Pylon.lean#L21) · [`D/Rain/Innings:47`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Rain/Innings.lean#L47) · [`D/Rain/Innings:89`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Rain/Innings.lean#L89) · [`A/Evaluation:71`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/AnalyticBridge/VERIFIED_RESET_STEP/Evaluation.lean#L71) · [`D/Mallow/Pediment:60`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Mallow/Pediment.lean#L60) · [`A/Trays:65`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/AnalyticBridge/VERIFIED_RESET_STEP/Trays.lean#L65) · [`A/Investor:115`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/AnalyticBridge/VERIFIED_RESET_STEP/Investor.lean#L115) · [`D/Graces/Eagles:54`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Graces/Eagles.lean#L54) · [`Ovens/Coffee:81`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Ovens/Coffee.lean#L81) · [`Progress/DIRECTED_RECIPE/Batch:70`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Progress/DIRECTED_RECIPE/Batch.lean#L70) · [`Progress/DIRECTED_RECIPE/Pellets:119`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Progress/DIRECTED_RECIPE/Pellets.lean#L119)

**The first density**

[`Extra/WILSON_STARTUP/Ownership:20`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/WILSON_STARTUP/Ownership.lean#L20) · [`Extra/WILSON_STARTUP/Packets:51`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/WILSON_STARTUP/Packets.lean#L51) · [`Extra/WILSON_STARTUP/Packets:82`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/WILSON_STARTUP/Packets.lean#L82) · [`Extra/WILSON_STARTUP/Gas:96`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/WILSON_STARTUP/Gas.lean#L96)
