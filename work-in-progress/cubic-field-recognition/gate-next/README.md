# Sharp universal minimum output count for fixed integer Born gates

**Public research draft — 26 December 2026 UTC.** Jason Gray. Original proofs from 26 December UTC. The results concern the scalar list axioms and coordinate-root row experiments in the [earlier minimum-output manuscript](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.pdf) ([exact source](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex)). They do not add physical axioms or derive those axioms from nature. The new proofs are not independently referee-reviewed or Lean-formalized.

| Original date, UTC (source commit) | Manuscript and result |
| --- | --- |
| 00:18:35 `d93e799369dea340967a6c302d020a453c07120d` | [Symmetric difference gates](2026-12-26-difference-gates.md): exact forcing criterion for the family with symmetric first two rows and nonzero difference rows. A difference coefficient must be coprime to one first-column letter, and one (possibly different) to the other. This resolves every member of the earlier infinite family of three-output gates. Joint obstructions can survive even where prime-by-prime tests pass. |
| 00:27:36 `85b27d4a1fb3e6651e1fdb211ff81ceacbd07e78` | [Six-output lower bound](2026-12-26-six-lower.md): for every order contained in $\mathbb Z+2\mathcal O_K$, no forcing gate with at most five outputs exists in the stated scalar sense. Modulo-four constraints from all embedding pairs force reduced columns to be distinct unit columns, preserving a non-Born valuation law. Tomographic claims carry the dimension and support qualifications in the source. |
| 00:37:32 `510c03d6e29fcf3d254727c209124d322be68933` | [Six-output construction](2026-12-26-six-upper.md) and [primitive-row forcing theorem](2026-12-26-primitive-rows.md): every mixed cubic order admits a single fixed two-input six-output lossless gate forcing scalar and coordinate-root tomographic Born rules. Together with the previous bound this claims a sharp **universal worst-case minimum of six**, with equality for the even-conductor suborders above. The earlier special paired-gate minimum is a restricted-family result, not a competing universal minimum. |
| 00:41:57 `5d4b23dea4b188169d942820a78c306b69c1e422` | [Completely split two](2026-12-26-split-two.md): the joint three reductions at a totally split prime two exclude three-output forcing. An exact maximal-order example of discriminant −431 has minimum four, disproving sufficiency of coprimality to six. |

**Open:** which individual orders have minimum three, four or five, and a full decision criterion for an arbitrary order. Local splitting restrictions and the global lifting/forcing questions must be distinguished.

## Verification

Fresh Python execution succeeded:
- [check_difference_gates.py](check_difference_gates.py) (SymPy): symbolic family, joint obstruction at 31 and 5, and six-input tree.
- [check_six.py](check_six.py): explicit six-output frame, all lower-bound checks, 80 tail directions and 88 switch cases.
- [check_split_two.py](check_split_two.py): discriminant −431 example and all 12 ordered nonpermutation triples.

These are exact finite/symbolic checks, not substitutes for the universal written deductions. The prior Lean evidence remains as originally archived and does not prove these extensions.

All five Markdown proofs and three checker files are exact source blobs at Math snapshot `5d4b23dea4b188169d942820a78c306b69c1e422`. See [source identities](../SOURCE-BLOBS.tsv) and [checksum manifest](../SHA256SUMS).
