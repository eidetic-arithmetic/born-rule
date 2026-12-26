# Sharp universal minimum output count for fixed integer Born gates

**Public research draft — 26 December 2026 UTC.** Jason Gray. Original proofs from 26 December UTC. The results concern the scalar list axioms and coordinate-root row experiments in the [earlier minimum-output manuscript](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.pdf) ([exact source](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex)). They do not add physical axioms or derive those axioms from nature. The new proofs are not independently referee-reviewed or Lean-formalized.

| Original date, UTC (source commit) | Manuscript and result |
| --- | --- |
| 00:18:35 `d93e799369dea340967a6c302d020a453c07120d` | [Symmetric difference gates](2026-12-26-difference-gates.md): exact forcing criterion for the family with symmetric first two rows and nonzero difference rows. A difference coefficient must be coprime to one first-column letter, and one (possibly different) to the other. This resolves every member of the earlier infinite family of three-output gates. Joint obstructions can survive even where prime-by-prime tests pass. |
| 00:27:36 `85b27d4a1fb3e6651e1fdb211ff81ceacbd07e78` | [Six-output lower bound](2026-12-26-six-lower.md): for every order contained in $\mathbb Z+2\mathcal O_K$, no forcing gate with at most five outputs exists in the stated scalar sense. Modulo-four constraints from all embedding pairs force reduced columns to be distinct unit columns, preserving a non-Born valuation law. Tomographic claims carry the dimension and support qualifications in the source. |
| 00:37:32 `510c03d6e29fcf3d254727c209124d322be68933` | [Six-output construction](2026-12-26-six-upper.md) and [primitive-row forcing theorem](2026-12-26-primitive-rows.md): every mixed cubic order admits a single fixed two-input six-output lossless gate forcing scalar and coordinate-root tomographic Born rules. Together with the previous bound this claims a sharp **universal worst-case minimum of six**, with equality for the even-conductor suborders above. The earlier special paired-gate minimum is a restricted-family result, not a competing universal minimum. |
| 00:41:57 `5d4b23dea4b188169d942820a78c306b69c1e422` | [Completely split two](2026-12-26-split-two.md): the joint three reductions at a totally split prime two exclude three-output forcing. An exact maximal-order example of discriminant −431 has minimum four, disproving sufficiency of coprimality to six. |

**Open:** which individual orders have minimum three, four or five, and a terminating decision for the exact minimum on an arbitrary order. The later continuation below gives a decision criterion for each specified finite menu, not a bounded search over all menus/orders. Local splitting restrictions and global lifting/forcing questions must be distinguished.

## Verification

Fresh Python execution succeeded:
- [check_difference_gates.py](check_difference_gates.py) (SymPy): symbolic family, joint obstruction at 31 and 5, and six-input tree.
- [check_six.py](check_six.py): explicit six-output frame, all lower-bound checks, 80 tail directions and 88 switch cases.
- [check_split_two.py](check_split_two.py): discriminant −431 example and all 12 ordered nonpermutation triples.

These are exact finite/symbolic checks, not substitutes for the universal written deductions. The prior Lean evidence remains as originally archived and does not prove these extensions.

All five Markdown proofs and three checker files are exact source blobs at Math snapshot `5d4b23dea4b188169d942820a78c306b69c1e422`. See [source identities](../SOURCE-BLOBS.tsv) and [checksum manifest](../SHA256SUMS).

## Second public continuation — 26 December 2026 UTC

The original six-output results above are unchanged. These later draft proofs classify **specified gates and finite menus**, rather than solving the minimum-output problem on every supplied order. Original checkpoints:

| Original date and source commit | Manuscript and claimed result |
| --- | --- |
| Dec 26 00:49:13 UTC, `6dcd7b18cc8439bc7c1a9d37cc31877813cef447` | [Cubic and quartic alternatives](2026-12-26-unit-return.md): under the stated centered conservation, minimum and rational irreducibility tests, the conserved score is degree three or four. Nonunit determinant of the return excludes the quartic; unique conserved-reading ray selects a single mixed cubic. Quartic unit-return examples include noncommuting substitutions. This is not a theorem selecting degree three from an arbitrary operational setup. |
| Dec 26 00:51:36 UTC, `074375733baf35e33e3e6cada0ae3dad13cdec68` | [Three-output matrix test](2026-12-26-three-test.md) and [trace-dual order parametrization](2026-12-26-three-orders.md): all six coefficients nonzero and no prime reducing a fixed three-output gate to a subpermutation characterize forcing. The order criterion parametrizes the possible matrices via self-dual trace lattices; it does not bound suborder/unit search. |
| Dec 26 00:56:28 UTC, `f2bb116d2dc847b1dfbdfbd2d22f7daeb62ad90f` | [Joint primes](2026-12-26-joint-primes.md): finite joint-prime criterion for a specified fully mixed two-input gate of any output count. One common surviving third row must serve all obstruction primes for the selected pair. |
| Dec 26 01:04:52 UTC, `5903f6567b52a692f98e7fb6751d4cf0ef8b7649` | [All finite menus](2026-12-26-all-menus.md): proposed exact decision procedure under the marked isometry and actual-list axioms. With a mixed row, scalar and coordinate-root tomographic forcing reduce to absence of a joint prime selection and pure-return weight obstruction. Those tests are finite; the pure case never forces scalar Born. |
| Dec 26 01:10:22 UTC, `26af85174fdb4a9ae37fded5f807e05da7e89241` | [Connected ternary examples](2026-12-26-menu-examples.md): explicit gates whose pair restrictions fail, while the full connected ternary gate forces the law; both finite obstructions are needed. |
| Dec 26 02:26:24 UTC, `5bb133355dcbdea87df66c0156046892282a77ec` | [Invisible labels](2026-12-26-invisible-labels.md) and [commuting gates](2026-12-26-commuting.md): extremal Hessian under centered conservation and the stated ambient minimum gives a single mixed cubic after quotient by rational invisible labels in the cubic case. Commuting list laws classified via positive semidefinite residue-space forms on the generated submodule and balanced places; more general noncommuting existence uses successive semidefinite tests. Arbitrary noncommuting uniqueness and exact per-order minimum remain open. |

**Fresh finite verification:** four new original Python scripts passed (SymPy 1.14.0 where required): `check_unit_return.py` (729 indexed entries, eight signed permutations and 36 reference coefficients), `check_layers.py` (degrees three and four, one to three hidden layers, branching test), `check_three_orders.py` (trace and Gram identities, ordered isometries, residue formula and examples), and `check_menus.py` (exact connected examples, both obstructions and every two-column restriction). These tests do not independently establish the universal proofs. No new Lean build. The gates and finite menus remain mathematical conditions; neither the physical list axioms nor physical amplitude-field selection is derived. Latest exact source snapshot `14d4cf83792073c86fa94f1c0b28b3d5bb182447`; see [source blob register](../SOURCE-BLOBS.tsv), checksums and the unchanged original proofs. Historical links in the originals are retained without rewriting; private navigation/handoff notes are not packaged.
