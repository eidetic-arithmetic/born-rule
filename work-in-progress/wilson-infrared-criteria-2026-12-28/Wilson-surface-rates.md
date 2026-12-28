# Sharper layer estimates on the Wilson history

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the proofs, source tracing and independent review. Use the geometry, notation and exact released construction of [Wilson surface](Wilson-surface.md#statement). In particular $L$ is fixed in physical units, $a=a_N$, $\beta$ is the actual coefficient, and $w$ is a number of adjacent lattice layers. Use a bounded number of such intervals with a fixed positive separation between reflected copies. All cutoff assertions are uniform for sufficiently small mesh at this $L$.

## 1. Ranges

Keep $a w=o(1)$ and write $\theta,\lambda_0$ for the two exponents in the table.

| Construction | $\theta$ | $\lambda_0$ |
|---|---:|---:|
| Original funded run, unchanged | $7/8$ | $2/5$ |
| One choice of the ratio floors and delays before the run | $1$ | $1$ |

For every $\epsilon>0$ and $0<\sigma<\lambda_0$ one has
$$
 \begin{split}
 |z|w^{1-\lambda_0+\epsilon}&\le\beta^{\theta-\epsilon}
     \quad\Longrightarrow\quad Z(z)\ne0,\quad
 \left\|\mathcal L(e^{zH})/Z(z)-\mathcal L(1)\right\|_r
                \le C(aw)^\sigma .
 \end{split}                                                        \tag{1}
$$
The normalized length on the real interval is also $O((aw)^\sigma)$. Thus one schedule suffices for **all** fixed powers $w\le\beta^C$ and all windows $|z|\le\beta^{1-\delta}$, $\delta>0$, with length $O(a^\sigma)$ for each $\sigma<1$ on that schedule. Choose $\epsilon$ small depending on $C,\delta$ and use a slightly larger decay exponent before absorbing $w$. On the unchanged run the single-layer conclusion includes $|z|\le\beta^{7/8-\epsilon}$. These are positive variation bounds in the stopped regime of [Wilson flow §4](Wilson-flow.md#4-a-square-root-bound-up-to-the-full-wilson-coefficient) when its symmetry and period requirements hold on the tori being tested.

The flat-jet version [Wilson surface (11)](Wilson-surface.md#8-order-beta-changes-with-a-vanishing-quadratic-term) replaces $\theta$ in (1) by $\theta+h/2-1$ for jets zero through order $h-1$, with the additional cap $|z|\le c\beta$ for small fixed $c$ and half that cap for length. In particular at bounded width the entire order-$\beta$ estimate now works already for $h=3$ even on the unchanged run. A relative change of an ordinary elementary Wilson coefficient has $h=2$. The full flow, its auxiliary volumes, and the physical gap remain open.

## 2. How large can the interaction halo be?

At a step with ratio $\ell$, write $x=b_i$, $b=b_{i+1}$, $Q$ for the original target, $Y$ for its Cash data, $g_0=b^{-\kappa}$ for its goal, $\kappa=-Q.\mathrm{rate}\in(0,1/2)$, $\rho=Q.\mathrm{relative}$, $\epsilon_0=Q.\varepsilon$, $r_0=B_i$, $F=\mathrm{preCost}(Q.\mathrm{halo}+5)$. The release paths below use the [same abbreviations and pin](Wilson-surface.md#source-guide).

Use Funded.paced, Funded.fixed and the step identifications in D/Graces/Momentum. We have $\ell\le\log x$, $x\sim b$ and support exponent 100. By D/Roof/Income.Sheltered.agenda, the expense earns at least 103, and $Q.\mathrm{halo}+5\le R.\mathrm{kit.span}(j,j')$ for the actual pair of stages. E/IssuePlan.Expense.worth and its two strict inequalities give $Q.\mathrm{exp}>103$. Thus $\rho>103+2\epsilon_0$. Original foam gives $10\rho F/\ell\le\epsilon_0$, so $c/\log b\le\epsilon_0<25$ using the original grants and intake exponent.

Unpack Funded.hasSky. FullVolume/Fares/Oz.Sky.fee gives $\exp(102\,\mathrm{toll}(R.\mathrm{kit.span}(j,j')))\le\ell$. By the definitions of Release.base and toll, the latter polynomial is $\mathrm{toll}(n)=(2(n+6)+1)^4$. Consequently
$$
             F=\mathrm{toll}(Q.\mathrm{halo}+5)
                    \le(\log\ell)/102=O(\log\log b).                \tag{2}
$$
In particular no fixed halo is assumed. Also put $M_0=Q.\mathrm{mark}$ and $v=\exp(-M_0/4)$. The definitions E/Threshold.mark, E/OptionCost.costs, P/Buy.quote, P/Delay.hatWin give $M_0=(\mu/4)\mathrm{fineMonitor}^2$. By D/Mallow/Eco.straw and D/Mallow/Stove.lauge,
$$
                   v=\mathrm{straw}/2\le b^{-K}                     \tag{3}
$$
eventually for each fixed $K$, by the two zero leaves in Wilson surface §7. This works with the issued $\mu$, which can vary by stage.

## 3. A smaller cost for nonlinear terms on the fixed run

Set $s=\sqrt{\log b}$ and $g=e^{-s}$. If $g_0>g$, keep the original target. Otherwise use this auxiliary target only for nonlinear terms,
$$
 \epsilon_*=\epsilon_0/2,\quad \delta_*=\epsilon_0/2,\quad
 Q_*.\mathrm{exp}=103+\epsilon_0/4,\quad
 Q_*.\mathrm{rate}=-1/s.                                         \tag{4}
$$
It satisfies E/OptionCost.Target for large $b$ with the original table and halo. Its goal is $g$, and $\rho_*=103+7\epsilon_0/4$ is bounded and at most $\rho$. Use $a_*=103$, $e_*=\epsilon_0/8$ and zero for all three auxiliary arguments $B,j,k$ of D/Daisy/Corral.Bikes. These arguments are distinct from the physical order, stage indices and cover radius.

**Raw quote.** In P/Buy.quote the gain, cap, spendSeed, extraSeed, packetRatio, markSeed and $q=1/2$ are unchanged. In P/Mixed.Buy the head decreases and spend is unchanged since extraSeed is zero. The packet condition survives by monotonicity of P/Charge.ratioCost in the head. The combined condition for either target reduces to $\mathrm{totalCharge}\le v$. The new tree cost is
$$
        4\,\mathrm{ballCost}(r_0)(v+g)/\delta_*
                         \le (\log b)^{O(1)}g=o(1).
$$
This checks the changed fields of acquired at the actual length. E/Issue.Invoices retains intake and GrantBodies, whose target dependence is through the same table. Keep the original alarms and functions in E/Batch.Cash. For the two Sales bounds, lowering the exponent and the extra tariff decreases each nonnegative summand, while $g\ge g_0$. Use P/Basic.budget_mono and E/Weights.Sales.raise. Packet income uses only cap, spendSeed and gain. This proves the invoices, fares and E/Weaving.armed without a new asymptotic purchase.

**Swung quote.** To prove Bikes.rev for arbitrary $\beta,C$ admitting the raw Buy, increase both optional and root caps by $R_*=g\exp(\rho_*F)$ and change $q$ to $h_*=\sqrt g$. Again the increment cancels in the combined condition. By (2), $R_*\le(\log b)^{O(1)}g$. Hence the new tree cost is at most $(\log b)^{O(1)}g\le h_*$. Reuse the original radius comparison, and $103+2e_*=Q_*.\mathrm{exp}$. The remaining price inequalities follow directly. At index zero the extract is $e^{\epsilon_*}$ and the tree yield for root cap $t$ is $t/(1-q)$. Thus the overture is $2e^{\epsilon_*}(v+g)$ and the two relevant swung ceilings are $e^{\epsilon_*}(v+g+R_*)/(1-h_*)$. In D/Daisy/Corral the prefactor in pledgeA is one, giving
$$
 0<\mathrm{pledgeA}_*/(1-h_*),\ \mathrm{pledgeQ}_*
                    \le (\log b)^{O(1)}g.
$$
Multiplication by $4\,\mathrm{ballCost}(r_0)/e_*$ still gives at most $h_*$ and $1/2$ respectively. These inequalities and $h_*\le1/2$ give all of Bikes. The new prices need neither an Expense nor the differentiated estimates of a Captain.

**Input bound.** At either choice write $\rho_c,\epsilon_c,g_c$ for the relative exponent, tariff and goal. Thus $\rho_c\le\rho$, $\epsilon_c\le\epsilon_0$ and $g_c\ge g$. Put $D_{\rm in}=A_{i+1}+B_{i+1}'$ and use weights on the fresh variables of [Wilson surface §4](Wilson-surface.md#4-an-unrestricted-marked-step) given by
$$
                 r_\alpha=\lambda w_{i+1}(I_\alpha),\qquad
                 \lambda=e^{-2s}/D_{\rm in}.                        \tag{5}
$$
Skip the zero input. The geometry in M/Permit.birthCost gives $m_i(\mathrm{birth}(\alpha))\le F+10Fm_{i+1}(X)/\ell$ for an atom on $X$. Hence
$$
 (\rho_c+1)m_i(\mathrm{birth}(\alpha))+2\epsilon_c m_{i+1}(X)
   \le(\rho_c+1)F+(13/4)\epsilon_0 m_{i+1}(X)
   \le(\rho_c+1)F+96m_{i+1}(X).
$$
Use original foam. Take child sites as markers in root_hit. Aggregate per designated child site, count at most $\ell^4$ such sites per parent and pass to Hit with one unit of exponent slack. Including complex splitting, the ratio of the result to the ribbon $g_c e^{\rho_cF}$ is at most
$$
       C (1+r_0)^4\ell^4 e^F \lambda D_{\rm in}/g_c
                    \le(\log b)^{O(1)}e^{-s}=o(1).
$$
The large exponential cancels even for unbounded $\rho$. Finish Plot by aggregating by badge as in M/Permit.deck and adding the armed bound.

*Same underlying data.* `Y.birth`, `supportP` and `unionP` use halo, radius, reps and tube but no pricing exponents, per `E/SalesRoot` lines 27–38. In `Mixed.lengths` and `Mixed.Allowed`, the potentially changing cost argument contributes only `extraSeed`, unchanged here. `Cash.opt` and `Cash.text` still have the same values by `E/Weaving` lines 23–31, since steamP, the budgets per letter and physical data are unchanged. `E/Colony` and `E/Powder` define the same `ThinP,ThickP`, seam, smallAt, largeAt, bookFoot, library, Fresh and inventories. Physical molecule functions in `M/Palette.act,color` (lines 31–42) depend on the actual table, halo, χ, width/order `o`, and `T,x,W,R`. These were all preserved, with the same Leafs. In `D/Daisy/Kiln` and `D/Daisy/Broom` the calibrated `entriesMill`, `trainedMill`, `depositsMill`, `cologneMill` and `smilesMill` are the identical functions. Thus both `M/Dreams.song,fete` have the same value at each scale, subset and configuration for the given slot prices. The numerical witnesses `tune`, `lace`, `bold`, `Ready`, and their ceilings are allowed to change. In particular the auxiliary `k=0` changes only pricing, never a song, fete, or vote. See `M/Wreath` lines 48, 73–89, `M/Garden` lines 37–62, and `M/Dreams` lines 31–63. For identifiers indexed by Cash, use the canonical identifications of the alphabets and support-indexed sets, keeping the original address maps.

*Log.* Denote the chosen pledgeA, pledgeQ and sailUp by $P_A,P_Q,h$ here. Repeat the `exponent` field of `M/Stage.usable` (lines 79–86) on the numerically chosen Cash and Plot. `Palette.fair` proves a `Paid` cap per song, `Palette.sizes` gives summability, and `Palette.lucent` gives Hit at `a+e≥103` for `P_A/(1-h)`, where the positional budget has the actual radius `r0` as in Stage. The `tones` function is the song minus its constant at `t=0` (`M/Record` line 22), so `Paid.sub` and `constant` give price at most twice that. Apply `M/Sate.flag_E`'s ingredients directly (`crystal` in `M/Jetty` with the per-address Paid limits), then `M/Magma.exquisite`'s tally (`M/Endow.towing`). `M/Accent.Loci,Towed` lines 28–29 bound the sum of **individual coefficient suprema**. Empty labels have zero contribution to the tones. In the repriced case this bound is $(\log b)^{O(1)}g$ by the bound in §3. In the fallback case the original Arrives `tailCost≤poster` gives `collars * P_A/(1-h)≤b^(-3κ/4)≤1` as in Wilson surface §7, step 3. Here the dropped term is nonnegative by original Bikes and Captain.balance, and `collars≥1` uses `shiftG≥1` and `exp(e)≥e^n/n!`. Thus the fallback log has price at most 2. Both estimates hold at exponent 103 after weakening.

*Gas.* `M/Steps.ready` (lines 90–98) uses `Palette.fairs` and `Palette.bright` to give `Paid` and Hit at `a≥103` and price `exp(-M0) * 2P_Q` on the chain indices. With auxiliary Cash repeat just this numerical part and transfer via the **original** `Refrain.visa`, using the original `Refrain.admitted` support equation in `transfer_budget`. This is valid because the original `shootK` is literally `stuff(original visa, same smilesMill composition)` by `Steps` lines 68–69. In `M/Pep.money2` use the original `at0` and `earned` for `term` and `licensed`, neither of which depends on Plot. Use the new `Paid` and Hit for the `bought` field, weakening `a` to 103. `2P_Q≤1` by Bikes.gains, and the mark is unchanged. In `M/Paprika.corps2` and `crowd2` use the original vapor data, first and second `Pungent` estimates in `M/Tray` lines 34–37, and both original `Motion.harvest` operations. They ask only for caps `0≤c≤exp(-M0)`, the original first vapor cap, and `stems` as the second hard input cap. `M/Stage` and `M/Signed.shiftK,pupilK` show the outputs read the same calls to `solid` and `final.frigid`, with original `Tap0`, `T0`, `T'`, and address list. The numerical certificates for `Motion.Pays` never enter those definitions (`M/Motion.harvest` lines 52–82). This gives Pays for the original pupilK at 101 and price `straw`. Apply `M/Sate.flag_K` and `M/Magma.excavation` to tally on the unchanged physical barcodes. Both original licenses and all scope properties remain those proved at the old small Plot.

*Exactness at larger prices.* Use `M/Stage.usable`, `M/Magma.scored`, `serenade`, `heavily`, and `selfie` at the sufficiently small scalar multiple of the input prices that gives original Plot, as in the base proof. For each address and each fresh subset `S`, the `M/Switch.value_subset` formula expresses its decode as the alternating finite-subset difference divided by `t^|S|`. In `M/Wreath.ways`, `M/Dreams`, `M/Record.tones`, and `M/Signed.pupilK`, multiplying every slot price by `h>0` is exactly substituting `ht` for `t`. Both $t\downarrow0$ limits exist from the two addresswise Paid models. Hence the jet is multiplied by `h^|S|`. It is cancelled by `h^(-|S|)` in the singleton `sing` substitutions from the base proof. This proves both numerical estimates are for the same coefficient at every original address and therefore after absolutely convergent tallying. In `crystal` take precisely the fresh weights (5). Each singleton phase divided by its own weight has price one. There is no change to addresses, singleton identities, flags, profile, history or fine-to-coarse push.

Suppose $D_{\rm in}\le b^{-c}$, $c>0$ fixed. Then $\lambda>1$ eventually. After pullback each fresh degree $l$ saves $\lambda^{-l}$ by submultiplicativity of the old weights. Thus in the incoming weights the nonlinear log at exponent 103 costs at most
$$
             2e^{4\sqrt{\log b}}D_{\rm in}^2=b^{o(1)}D_{\rm in}^2.       \tag{6}
$$
The full gas at 101 costs at most straw, and the marked part at most $\lambda^{-1}\mathrm{straw}\le b^{-K}D_{\rm in}$ for any fixed $K$.

## 4. A stronger linear gain when selecting the schedule

Here we work only on the second line of the table. We strengthen one bound in addition to the choices of Wilson surface §1. At the transition from stage $j$ to $j'$ use the auxiliary number
$$
       U=\frac{\ell^{-4+1/(j+3)}}{2\,\mathrm{host}(G,P,3)}
$$
where $P$ is the lower stage profile. Keep the old estimates. Request also the inequalities using $U$ in place of $\mathrm{winG}(3)$ in oldP and PostB. Only the cases with goodD at $d=3$ are needed.

1. **Before choosing the ratios**, enlarge the floor in D/Graces/Crowns.correspond at Integration/RG05Preconstruction/Expenses. In aspirations the two price constants $Z,E$ and the host have been fixed before the ratio. The two comparisons are $Z\ell^{-4},E\ell^{-4}\le U/2$. Both follow eventually since $\ell^{1/(j+3)}$ diverges at this fixed stage. Keep the very same glider, priceA, priceB and Release.accepts witnesses at the selected length. Use the same finite collection over the possible lower stages. All purchases made for every sufficiently large ratio remain valid.

2. **After choosing the ratios**, impose the extra inequalities in D/Graces/Maya.bends when enlarging the delay for reacts in the same Expenses proof. For fixed stage and ratio $U>0$ is now constant. The proof uses exactly positivity of this target to make tuition and $\exp(\mathrm{Release.base})|f(x)|$ small by Mercury.tutored and tuned. Rented and Plented are unaltered. Keep these witnesses alongside Cruise, for all higher delays as before.
3. In D/Graces/Momentum.crowning apply the extra oldP and PostB inequalities to the same input. On large supports use the new tuition bound via hazy. On the other supports use the same fades estimate and pay $U/2$ for its error by the new heat bound. In the short and remaining cases use hinges and flood respectively, paying the other $U/2$ with priceA or priceB and the improved comparisons from step 1. These are all uses of the numerical target in crowning. The support, derivative order and vanishing hypotheses are unaltered. The resulting multiplier on reservedMass is $U$.

Thus every regular child costs $O(\ell^{-3-\lambda_0+o(1)})$ on either line of the table. This includes the non-prince terms, using the poster bound from Wilson surface §7. One choice suffices for all $\sigma<1$ in the second line. The larger floors and delays are set before the original extraction and observable choices.

## 5. Saving powers of the width

The width enters only until the current spacing reaches $aw$. Use the copy weights of Wilson surface §2 with
$$
     q_i=\max(1,a_i/(aw))^\sigma,\quad
     R_i=a_i/a,\quad \omega=1-\theta,\qquad
     D_i=A_i+b_i^{\omega+\epsilon/8}B_i'.
$$
By restriction take $0<\epsilon<1/4$. The startup estimates give
$$
    w^{1-\lambda_0+\epsilon}D_N\le b_N^{-\omega-3\epsilon/4}.
$$
This uses the small factor on nonempty gas coefficients for large $w$. In the flat case the same inequality follows from the higher-order derivative bound and the cap on $|z|$.

Bootstrap $D_{i+1}\le b^{-\omega-\epsilon/2}$. At $q_{i+1}$ weights the regular output costs at most
$$
     C t_i\ell^{-\lambda_0+o(1)} A_{i+1}
        + b^{\omega+o(1)} B_{i+1}' .
$$
Use [the linear estimates](Wilson-surface.md#4-an-unrestricted-marked-step) with (2) of that note for $\omega=0$, and §7 there for $\omega=1/8$. The rough part uses (6) above. The linear cost from $B_{i+1}'$, divided by $D_{i+1}$, is at most $b^{-\epsilon/8+o(1)}$. The weighted nonlinear cost divided by $D_{i+1}$ is at most $b^{-3\epsilon/8+o(1)}$. The marked gas and the scalar compensation have arbitrary fixed inverse powers available. In changing weights, $q_i/q_{i+1}\le\ell^\sigma$ so the same spare support exponent as in Wilson surface §5 absorbs all but one copy weight. The uncentered log price entering that compensation is at most $b^{-\epsilon/4}$ eventually by the bootstrap and $\ell=b^{o(1)}$.

Take $0<2\delta<\min(\epsilon,\lambda_0-\sigma)$. For all sufficiently deep steps, since $\ell\to\infty$ and $\ell\le\log x$,
$$
             D_i\le (t_i/5)\ell^{-\lambda_0+\delta}
                            (q_i/q_{i+1})D_{i+1}.                  \tag{7}
$$
Here the five is absorbed in the fixed positive exponent slack. The product of $t_i/5$ over any terminal stretch from $N$ down to $i$ is at most $\min(w,R_i)$ by the telescoping comparison of Wilson surface §5. Hence
$$
 D_i\le D_N\,\min(w,R_i)R_i^{-\lambda_0+\delta}
                         \max(1,R_i/w)^\sigma
       \le D_N w^{1-\lambda_0+2\delta}R_i^{-\delta}.                \tag{8}
$$

Check the two cases $R_i\le w$ and $R_i\ge w$ separately. This closes the bootstrap by $b_i\le b_N$ and leaves geometric decay to a fixed terminal level. It also applies up to a constant to the uncentered regular term at each step by the same last-step comparison. The sum for one tagged scalar is $o(1)$ as before. In [the multi-copy scalar sum and terminal deletion](Wilson-surface.md#6-terminal-estimate-and-deletion) replace $a_N^{-\sigma}$ by $(aw)^{-\sigma}$. Passing from $q_i$ to that number still costs at most $a_i^{-\sigma}$ per copy, and the same physical separation estimate pays it. This proves (1). For length apply Cauchy on a doubled disk, first decreasing $\epsilon$ and using the stated cap margin.

In particular for a collar with $w=O(\beta^2)$, as in the [logarithmic width choice](Wilson-flow.md#2-uniform-control-of-the-initial-positive-variation), the preselected version requires no fixed loss in the exponent of $\beta$ other than the arbitrarily small $\delta$ of §1. The estimates are centered on the homogeneous torus. They do not justify restarting the same argument at a coefficient already shifted by the width of the disk.

[Finite replay](checks/check_wilson_surface.py) also checks (8) across the width threshold.

## Additional source guide

Abbreviations as in [Wilson surface](Wilson-surface.md#source-guide).

**Geometry and numerical estimates**

[`D/Roof/Income:20`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Roof/Income.lean#L20) · [`FullVolume/Fares/Oz:22`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Fares/Oz.lean#L22) · [`PhysicalNext/V9_JOINT_ENDPOINT_LOAD/Heir/Fusion:58`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/V9_JOINT_ENDPOINT_LOAD/Heir/Fusion.lean#L58) · [`Planned/ATOM_REGULAR_ESTIMATE/Geometry:50`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Planned/ATOM_REGULAR_ESTIMATE/Geometry.lean#L50) · [`P/Footprint:139`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/ABSOLUTE_SUMS/Footprint.lean#L139) · [`P/Animals:148`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/ABSOLUTE_SUMS/Animals.lean#L148) · [`E/Threshold:65`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/AnalyticNext/CONNECTED_ACTIVITY_JETS_E6/Threshold.lean#L65) · [`P/Delay:28`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/ABSOLUTE_SUMS/Delay.lean#L28) · [`D/Mallow/Eco:53`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Mallow/Eco.lean#L53) · [`P/Charge:22`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/ABSOLUTE_SUMS/Charge.lean#L22) · [`P/Weigh:50`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/ABSOLUTE_SUMS/Weigh.lean#L50) · [`P/Mixed:47`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/ABSOLUTE_SUMS/Mixed.lean#L47) · [`P/Basic:45`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/ABSOLUTE_SUMS/Basic.lean#L45) · [`E/Weaving:23`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/AnalyticNext/CONNECTED_ACTIVITY_JETS_E6/Weaving.lean#L23) · [`P/Reserves:95`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/ABSOLUTE_SUMS/Reserves.lean#L95) · [`Extra/MULTISOURCE_BOUNDS/Root:161`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/MULTISOURCE_BOUNDS/Root.lean#L161)

**Identity of coefficients**

[`E/SalesRoot:27`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/AnalyticNext/CONNECTED_ACTIVITY_JETS_E6/SalesRoot.lean#L27) · [`D/Daisy/Kiln:19`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Daisy/Kiln.lean#L19) · [`M/Wreath:48`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Wreath.lean#L48) · [`M/Garden:37`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Garden.lean#L37) · [`M/Jetty:13`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Jetty.lean#L13) · [`M/Endow:13`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Endow.lean#L13) · [`M/Steps:68`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Steps.lean#L68) · [`M/Tray:34`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Tray.lean#L34) · [`M/Motion:52`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Motion.lean#L52)

**Choosing ratios and delays**

[`Integration/RG05Preconstruction/Expenses:46`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Integration/RG05Preconstruction/Expenses.lean#L46) · [`Integration/RG05Preconstruction/Expenses:69`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Integration/RG05Preconstruction/Expenses.lean#L69) · [`D/Graces/Crowns:49`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Graces/Crowns.lean#L49) · [`D/Graces/Maya:22`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Graces/Maya.lean#L22) · [`D/Mercury/Assure:25`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Mercury/Assure.lean#L25) · [`D/Mercury/Riddle:24`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Mercury/Riddle.lean#L24) · [`D/Graces/Momentum:68`](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Graces/Momentum.lean#L68)
