# The Compact Charged State

**Public research draft, 26 December 2026 UTC.** Jason Gray, assisted by OpenAI. Original manuscript work and previous releases are preserved. The latest original proof checkpoints are 26 December 00:42–02:40 UTC. This is conditional mathematical physics, not a controlled M-theory compactification, a general no-go theorem, or an independent verification of the physical theory.

[Current manuscript, §§1–78 (218 pages as recorded in the original guide)](The-Compact-Charged-State.pdf) · [Exact LaTeX](The-Compact-Charged-State.tex) · [Previous 135-page PDF](The-Compact-Charged-State-135p.pdf) · [Previous 135-page LaTeX](The-Compact-Charged-State-135p.tex) · [Exact previous release guide, all checkpoints through §56 and verification](https://github.com/eidetic-arithmetic/born-rule/blob/9bb447db0d36968ada08f21b2ec77edf3822e981/work-in-progress/de-sitter-witnesses/compact-charged-state/README.md).

[The Arithmetic of de Sitter Witnesses](../The-Arithmetic-of-de-Sitter-Witnesses.pdf) ([TeX](../The-Arithmetic-of-de-Sitter-Witnesses.tex), through §137) remains unchanged. Earlier sequel versions remain separately available here. Prefix I refers to that first manuscript.

## New proof checkpoints (UTC)

| Original date and source commit | New analysis (read hypotheses in the manuscript) |
| --- | --- |
| Dec 26 00:42:38 UTC, `833015ec34680b61aa8840081806a55c3df66a86` | §§57–59: spin-index comparison scalar, noncommuting wall squares and signed pressure on a restricted closed-double geometry. |
| Dec 26 00:50:23 UTC, `73a2d4b3693a9112dec37cc2ecb2ae33ef6549f9` | §§60–61: arbitrary external warp, clipped multipliers, fitted-exterior pressure bound; internal circle symmetries still assumed. |
| Dec 26 00:59:19 UTC, `f6ac1f40ad649b03fecaa846c14d946f5d6f98f1` | §§62–63: projected winding pressure from printed lengths, regular cut pressure and fixed free comparison; full dressed stress is open. |
| Dec 26 01:02:46 UTC, `09434ee722f90a49d7e3bb9af8d180ad11bd4aa2` | §64: spin-two form/Higuchi threshold absorbs inverse-warp variance, conditional tensor lift and Planck floor on fitted geometry. |
| Dec 26 01:11:37 UTC, `c4a9b5b4df98854608eb0d8673b3cbb9621fd521` | §65: weighted virial and quadratic interaction/source error in the specified projected kinetic regulator. |
| Dec 26 01:24:20 UTC, `674218d0cfbcdae4f698f152f311773eae440dd3` | §66: two-sided projected Chern–Simons pressure bounds using second moments, sharp cutoff and Gaussian integrations. |
| Dec 26 01:36:07 UTC, `1044607492fcb260734d5844741d69782775fd68` | §§67–68: Gauss-projected regulated ground state on the specified four-cut exterior, uniform energy excess below 0.0016 and pressure change below 0.13 against its own free trace. Distinct free subtractions need matching. |
| Dec 26 01:38:21 UTC, `d1c8cf108bb2722cb3f5a19322bca87b0e9229d7` | §69: localized physical mixed bracket, filtered winding lower bound with specified image subtractions, not identification of the projected ground state with the full physical one. |
| Dec 26 01:52:53 UTC, `7acd94fab08ab06bd36a1e5b4b68d6e4d8df39bf` | §§70–72: conditional exclusion of accumulation in analytic static charts; joint projected sphere gauge trace with fixed mesh. Extension to growing volume/full charged core open. |
| Dec 26 02:08:13 UTC, `4f866f421aa36fea824d8e337431ce5e96d661e2` | §§73–74: soft curvature and finite-band local stress response, conditional on matched inverse, locality/moment and spectral inputs; arbitrary horizon-distance correlations not removed. |
| Dec 26 02:22:37 UTC, `5b2714ffda6a2da42c01ae74972ab1a21952cd70` | §§75–76: fixed supersymmetry cut obstruction for the stated domain and tensor hypotheses; moving/transmitting cut not equivalent to fixed cut. |
| Dec 26 02:35:58 UTC, `36a41b61dd5c0f6f3207e6bf6b2c1216a52e012b` | §77: filled nil-cover conformal eigenfunction and transmitted stress, stress–tensor–cap fraction trade. |
| Dec 26 02:40:00 UTC, `a239229771b8971e213e49f0a14747d2d6414912` | §78: arbitrary cap metrics on the standard filled translation cover, including equality at the spin-two threshold, using a self-consistent Dirac mass. On the printed exterior the scaled Planck energy minus measured signed energy is >34,000 in the specified test; the actual physical signed energy, changed law/domain, topology and charged source terms are not established. No physical no-go theorem. |

**Open:** deriving physical corrected stress, charge source and the full renormalized subtraction on the same prepared compact state, including dressed current product I.(126), the physical tensor law and matching domains, and construction/exclusion of an actual controlled positive vacuum or general accumulation. The conditional inequalities and regulated constructions solve particular tests, not the physical correspondence.

## Verification

Fresh execution of the original scripts with Python 3 (assertions enabled), mpmath 1.3.0 where applicable:
- [winding_pressure.py](winding_pressure.py): exact rational finite winding sums and stated tail bounds. Half-grid winding value enclosed in [11627.80421026, 11627.80466051] and first directional derivative in [23325.96522743, 23325.97286544].
- [projected_pressure.py](projected_pressure.py): interval arithmetic in the specified projected band, parity labels 53 and 38 (21 and 24 reflection-fixed), stationary quadratic coefficients and moment bounds, at weight .27 form insertion 4231927.54103524 and full insertion −2383855.62118335 within the script’s enclosures.
- [cut_ground.py](cut_ground.py), using the same winding constants: 53 and 3 labels, scalar bounds 5705563.46255 and 16610.42377, ordinary zero-point bound 1822262.65506; all stated rational pressure and energy inequalities in the test passed.
- Earlier exact finite checks, dependencies and source identities remain in the [previous guide](https://github.com/eidetic-arithmetic/born-rule/blob/9bb447db0d36968ada08f21b2ec77edf3822e981/work-in-progress/de-sitter-witnesses/compact-charged-state/README.md).

The scripts test finite calculations and stated regulator estimates only. No fresh full analytic proof audit, Lean or LaTeX rebuild, independent physical matching, or pagination replay. The current PDF, LaTeX and three new Python files are unchanged source objects at Math snapshot `14d4cf83792073c86fa94f1c0b28b3d5bb182447`, latest manuscript change `a239229771b8971e213e49f0a14747d2d6414912` (26 Dec 02:40:00 UTC). The previous 135-page edition is archived without alteration. The public package omits private planning notes.

| File | Source Git blob | SHA-256 |
| --- | --- | --- |
| `The-Compact-Charged-State.pdf` | `c9df42507a8ebf34e9f181e6b20db0a6f3167d3c` | `9eeb24617fd72c837e31ecc01dcb26718b05c7cf44eb0403fa1e3f73dcc3e382` |
| `The-Compact-Charged-State.tex` | `a0f76f38535bf4e565fef4f26efa079f4706e19f` | `8c4976ee45e416896387774dedfc31cdbb67a8b95f021e78974959c28cbd5cc6` |
| `cut_ground.py` | `eb1c9ff04a39ae302e883a1f450dde5a661258e7` | `3fa4b16ed029dd7b34cfeb2976feac0afe1709c0fea83c6d7a3bc5c0367bdc2e` |
| `projected_pressure.py` | `7c1115b3fc25c2c07e2c4bf6a814f41bf9684f1c` | `c8bc10ea50dd35e86cff5964c75235e1b1f0540173e38af22c300c30ee8562d3` |
| `winding_pressure.py` | `c1cb6796ee9042c66663ac3e27481e10935178f8` | `96b39f705368278bad10288e1baf7e8fbb07e455be55ca345ecbb90d24c9de8c` |
