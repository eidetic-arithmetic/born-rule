# The Compact Charged State

**Public research draft — 26 December 2026 UTC.** Jason Gray, assisted by OpenAI. Latest source checkpoint 12:38:38 UTC. Conditional mathematical physics; not a controlled M-theory compactification, universal no-go theorem, nor independently verified physical theory.

[Current manuscript §§1–124 (381 pages, as recorded in the source guide)](The-Compact-Charged-State.pdf) · [exact TeX](The-Compact-Charged-State.tex) · [previous 313-page PDF](The-Compact-Charged-State-313p.pdf) · [previous 313-page TeX](The-Compact-Charged-State-313p.tex) · [previous guide §§1–101](https://github.com/eidetic-arithmetic/born-rule/blob/97a94deaca29bf61f028d5609853a95dfdcab36b/work-in-progress/de-sitter-witnesses/compact-charged-state/README.md).

[The Arithmetic of de Sitter Witnesses](../The-Arithmetic-of-de-Sitter-Witnesses.pdf) ([TeX](../The-Arithmetic-of-de-Sitter-Witnesses.tex), 321 pages) remains unchanged. I refers to that manuscript and II to the present sequel. Earlier versions remain available.

## New conditional mathematical results, §§102–124

- §§102–105 (10:44–10:50 UTC, `35fa8fb26f`, `c63b9ca201`): a plateau winding test and local Gaussian determinant give opposite signs under the stated covariance growth conditions. A tunable light tensor can compensate the winding in the operator model; neighboring kinetic sign tests and Hodge/ghost complex arguments force a cost in the metric block. If its trace pays the winding and the kinetic sign persists under the specified variations, a positive eigenvalue is (o(V^{-2})) and the covariance and compressed second-derivative tests impose a large response. This is not unconditional control of an interacting stress.
- §§106–110 (10:59–11:16 UTC, `5d2eaae5cf`, `4ab8b1bca2`, `c0616ac526`): conditional concentration, entropy/dilation estimates, Gaussian mean and variance reduction, and ordered fourth-moment and thermal spectral tests. A normalized displacement with deviation at most (V^{-\gamma+o(1)}) forces transferred probability above ((2\gamma-\delta)\log V); a clipped thermal commutator controls a growing window under the stated integrability. Physical accessibility and subtraction still require identification.
- §§111–113 (11:31–11:42 UTC, `a5f4a85f70`, `696447d900`): the nineteen-form-probe/sixteen-spinor calculation forces a negative square for the stated open-current combination, and positive extensions pay relation squares under exact normalization. A separating vector or a specified modular bound constrains interrupted zeros. Three separately conserved currents under electric variations yield an obstruction to a common linear assignment under faithful outside preparations. Pure-state countermodels, common-preparation and dressing qualifications are essential.
- §§114–117 (11:56–12:07 UTC, `e3a271ddf7`, `7bdfd156b8`): under localization and current-pairing preservation, local representation recovers the mixed electric Gram matrices at fixed geometry/magnetic field. Distinct strengths constrain same-label local cross pairings and, under the stated separability, normalization, domain and disjoint-support anticommutation tests, only countably many strengths fit the same separable local response. A tracial Clifford model attains the countable case.
- §§118–120 (12:14–12:24 UTC, `17a22e2ef9`, `f361c45c1c`): retaining a fixed positive fraction of the common-label overlap forces a sharp nonlocal cost, first (n) singular values growing at least as (n^{6/7}); a positive boundary-trace algebra attains the growth. Under the specified ordered tests the closed product is canonical for arbitrary smooth electric fields, including distributional contact cancellation across zeros. These constructions concern the specified measured operations, not a derivation of the physical interacting charge.
- §§121–124 (12:33–12:38 UTC, `bf7aa572c5`, `380a836e4f`): autonomous external gravitino polarization in the two-derivative ordinary family and the positive-frequency prescription give a local strength measurement, variance (O(L^{-5})), disjoint local representations for fixed operators, and relative instantaneous excitation energy of order at least ((s-t)^2L^6). Changing the operators on overlapping vectors costs singular decay no faster on both than (j^{-1/7}). The explicit direct-integral model realizes a central strength with a conjugate coordinate in an enlarged algebra and sharp response sum (n^{6/7}). This model is not identification of that coordinate with a physical compact three-form smear, nor absolute renormalized stress.

**Open:** actual interacting compact-current product I.(126), physical normalization and common domain/intermediate channels, source-dressed weighted stress and physical renormalized subtraction, existence or general obstruction for controlled positive vacua. No general physical existence/no-go claim follows from these conditional results.

## Verification and provenance

Exact paired manuscript files and two new original checkers are from Math snapshot `5c4d7833eec64c3614aa95c1365febabb65be841`; latest manuscript source change `380a836e4fb79bdd2b68265243eae55afd7f30d0`. The archived 313-page edition remains byte-identical. Both new original Python checks freshly passed from exact source bytes, with prior exact checker dependencies:

- [check_electric_contacts.py](check_electric_contacts.py): ten retained degree masks; full rank 368 except the external pair at rank 367, restored to 368 by either specified row.
- [check_odd_port.py](check_odd_port.py): exactly negative six-response square −1 at unit normalization, strict certificates for 19 probes / 9 relations with penalty 80, and 40 probes / 30 relations with penalty 4.

These are finite matrix and rational checks, not independent specialist verification of the analytic proof or physical hypotheses. No fresh LaTeX rebuild or Lean formalization. No externally supplied BFSS program or private handoff is included.

| File | Source Git blob | SHA-256 |
| --- | --- | --- |
| `The-Compact-Charged-State.pdf` | `5705cdc15a6d73bfcf57f3cf116cbc08e6aa5dbc` | `a11dc7cf6e8b93f30bea2186b7f55f45c1e00c1820aa3962cc722ca7773b7e0d` |
| `The-Compact-Charged-State.tex` | `159e2c563642b2c1a7788fac157cce864742c4ad` | `081585dae19c6143fdc93aa4588d691ba337a23395977b793d3e47b6dd673f3b` |
| `check_electric_contacts.py` | `406c3e29be20016177c5c4084c069baaa54035d8` | `92268d772307694f662ea27815ab17d853b2c7c94a83231184d290625c3f94b1` |
| `check_odd_port.py` | `e2d53f1f54bb8b962affe2c0c417981b4910a9c0` | `ffb0a51bfd339cfa3815335e3c34497957b168398628e626c49d09aa235d68e9` |
