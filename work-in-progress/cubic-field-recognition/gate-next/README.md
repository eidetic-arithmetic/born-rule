# Sharp universal minimum output count for fixed integer Born gates

**27 December 2026 UTC — public research-draft continuation. Jason Gray and Nick Etz • Eidetic Arithmetic.** Source pin `52a29c14fca93c0aeaef5ff135ef8358aecc6e00` (13:26:54 UTC), exact original blobs and public bytes tracked in the [14:42 sync ledger](../../SOURCE-BLOBS-2026-12-27-1442.tsv). Prior editions retained. No new compilation, specialist proof audit or Lean replay is asserted.

[Twin unary](twin-unary.md) and [four scalar wires](four-wires.md) give narrower sufficient spectator tests for the scalar Born law under the fixed cubic gate, equality of simultaneous labels, interchange and operated total, allowing circuit memory. The latter adds only the specified comparison at four distinct occurrences. [Repeated generators](repeated-generators.md) requires no spectator comparison and proves that a defective history yields arbitrarily large disjoint equal-copy groups generating the whole initial ideal (including the exceptional norm-three prime); at least one group has a deficit. This structural alternative does not exclude defective histories. The fully unrestricted Born-law uniqueness from a single operated total alone remains open. Exact Python checkers and prior dependencies retained, no fresh replay or independent proof audit.

**27 December 2026 UTC — public research-draft continuation. Jason Gray and Nick Etz • Eidetic Arithmetic.** Source pin `4c989cf17f095dfa4f5caf850b7fc9fbb03e8486` (12:42:18 UTC). Exact source identities and changes are recorded in [the continuation ledger](../../SOURCE-BLOBS-2026-12-27-1242.tsv). The earlier edition is retained in Git history. No new compile, Lean replay or independent full proof audit is asserted.

[Selected readings](selected-readings.md) reduce the spectator comparisons to the three specified ratio cases. [Unused copies](unused-copies.md) reduces them to protected gates with duplicate inputs and spectator-neighbor labels. [Copy obstructions](copy-obstructions.md) gives restricted finite-depth countermodels and a contraction result for active output pairs, not unrestricted counterexamples. [Unit pair group](unit-pair-group.md) identifies the subgroup preserving the unordered partition of P¹(F₃) and reduces a nonzero active pair to its ideal generator, under the allowed words. The one-total-only Born law with unrestricted circuit memory remains open.

**Attribution edition (27 December 2026 UTC): Jason Gray and Nick Etz, Eidetic Arithmetic research programme.** Current manuscript copies carry this visible credit; the mathematics, acknowledgments and independent-review labels are unchanged. The exact prior source edition remains at public commit `6f52fb89edaa1d87c451022b27d90b41f774c352`. Source Git identities and historical source checksums below (or in SOURCE-BLOBS.tsv) describe those original bytes, not the credit-only editions. See [credit-edition ledger](../../ATTRIBUTION-EDITION.tsv) and current checksum manifests. Where an existing PDF is present, its title-page header and author metadata were amended without replacing the historical byline or rebuilding the mathematical pages.

**Latest output-count result (26 December 2026 UTC):** [the output theorem](four-or-six.md#the-output-theorem) excludes five as a minimum; the possible scalar minima are 3, 4, 6. [Eighth continuation and replay](#eighth-public-continuation--26-december-2026-utc-through-184129).

**[New circuit-memory and combined conservation proofs, 27 December UTC](#tenth-public-continuation--27-december-2026-utc-through-014510).**

**Public research draft — 26 December 2026 UTC.** Jason Gray. Original proofs from 26 December UTC. The results concern the scalar list axioms and coordinate-root row experiments in the [earlier minimum-output manuscript](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.pdf) ([exact source](../minimum-output-gate/Minimum-Output-Gate-for-the-Born-Rule.tex)). They do not add physical axioms or derive those axioms from nature. The new proofs are not independently referee-reviewed or Lean-formalized.

| Original date, UTC (source commit) | Manuscript and result |
| --- | --- |
| 00:18:35 `d93e799369dea340967a6c302d020a453c07120d` | [Symmetric difference gates](2026-12-26-difference-gates.md): exact forcing criterion for the family with symmetric first two rows and nonzero difference rows. A difference coefficient must be coprime to one first-column letter, and one (possibly different) to the other. This resolves every member of the earlier infinite family of three-output gates. Joint obstructions can survive even where prime-by-prime tests pass. |
| 00:27:36 `85b27d4a1fb3e6651e1fdb211ff81ceacbd07e78` | [Six-output lower bound](2026-12-26-six-lower.md): for every order contained in $\mathbb Z+2\mathcal O_K$, no forcing gate with at most five outputs exists in the stated scalar sense. Modulo-four constraints from all embedding pairs force reduced columns to be distinct unit columns, preserving a non-Born valuation law. Tomographic claims carry the dimension and support qualifications in the source. |
| 00:37:32 `510c03d6e29fcf3d254727c209124d322be68933` | [Six-output construction](2026-12-26-six-upper.md) and [primitive-row forcing theorem](2026-12-26-primitive-rows.md): every mixed cubic order admits a single fixed two-input six-output lossless gate forcing scalar and coordinate-root tomographic Born rules. Together with the previous bound this claims a sharp **universal worst-case minimum of six**, with equality for the even-conductor suborders above. The earlier special paired-gate minimum is a restricted-family result, not a competing universal minimum. |
| 00:41:57 `5d4b23dea4b188169d942820a78c306b69c1e422` | [Completely split two](2026-12-26-split-two.md): the joint three reductions at a totally split prime two exclude three-output forcing. An exact maximal-order example of discriminant −431 has minimum four, disproving sufficiency of coprimality to six. |

**Historical open question (first edition):** the individual minima and a terminating decision on an arbitrary order. The seventh continuation proves the only possible minima are 3, 4, and 6; the residual three-versus-four problem remains. The later continuation below gives a decision criterion for each specified finite menu, not a bounded search over all menus/orders. Local splitting restrictions and global lifting/forcing questions must be distinguished.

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


## Third public continuation — 26 December 2026 UTC, through 08:41:33

These are new exact-source research drafts, still within the stated actual-list axioms, not the physical derivation of those axioms.

| Original checkpoint UTC | Claimed result |
| --- | --- |
| 07:52:55 `d9f8df2159848938a1560104d373248ff9016491`, 07:59:33 `582e977a4cf5110c066521094ff39f07da468e81`, 08:11:54 `8e91790d927211d5182656e8aebbd97c3afc3a8f` | [All paired gates](2026-12-26-all-paired.md) and [finite decision](2026-12-26-paired-decision.md). For the paired sum/difference menu with the return a member of the mixed family, including singular and noncommuting maps, a finite rational-semialgebraic procedure decides existence and uniqueness; on a nonunique system it produces two laws differing on a pair. The operated mass is conserved even when the outputs all vanish. |
| 08:11:54–08:26:01, final commuting source `01f38db998782b45dee5cb136109e78c71e26634` | [Pure-path mass](2026-12-26-external.md) and [commuting arbitrary returns](2026-12-26-external-commuting.md). With an independent return the infinitely mixed paths produce a conserved quadratic form; the full criterion applies under the stated copying condition. For commuting integer operators arbitrary returns are decidable using the three place/prime tests and local algebra test. Unrestricted noncommuting external returns are not settled. |
| 08:18:16 `3619badbf19ec0da44b3cea07e8a5055e4bcc407`, 08:33:00 `0f177ee890bbed08da83d537f898776865e969fd` | [Four-output vector gate](2026-12-26-four-vector.md) and [history theorem](2026-12-26-history.md). For one noncommuting gate in each complex dimension, every starting vector list forces the Born law; matrix lists carry a single positive semidefinite Hermitian form on the generated row space through all descendants. |
| 08:32:42 `8dc1777ea3bca8b5f4ef3a0101dba3451f4517bb` | [Three-output vector gate](2026-12-26-three-vector.md): the discriminant −31 sum-zero lattice supports a sharp three-output two-input gate in every complex dimension; arbitrary column counts, one Hermitian form from any start and exact one-final-list tomography count. The per-order scalar minimum is distinct. |
| 08:41:33 `15439caa3ce46c05b8aee2bb0624b360ee34bfad` | [Standard vector lattice and unary obstruction](2026-12-26-three-sharp.md): a second three-output construction on the ordinary coordinate lattice over the same mixed cubic field. A unary gate, even with singular daughter maps and arbitrarily many outputs, cannot force the vector law; across choices of mixed cubic order, three is the minimum for a single fixed integer gate in each dimension. This does not assert that every fixed order attains three. |

Fresh Python runs on the exact new checkers passed: [four-vector](check_four_vector.py), 55 shapes in dimensions 1–10, 805 gates recover all 100 matrix units in the dimension-ten example; [history](check_history.py), 44 pairs of histories with multiplicities; [three-vector](check_three_vector.py), 60 final lists of the claimed size, total and full rank (10 columns: 68 gates, 101 final readings, rank 100). The checkers test finite constructions, not an independent audit of the universal deductions. No new Lean formalization or specialist review is asserted.

Eight original Markdown proofs and three checkers are exact Git blobs from Math snapshot `15439caa3ce46c05b8aee2bb0624b360ee34bfad`; the thirteen previous original Markdown files and the seven earlier checkers retain their public Git identities (see [source registry](../SOURCE-BLOBS.tsv) and [checksums](../SHA256SUMS)). Historical links to private navigation and handoff pages are retained as in the originals; only mathematical proofs and checkers are included here. Published scope continues to be the stated operational mathematics, not selection of a physical amplitude field or empirical theory.


## Fourth public continuation — 26 December 2026 UTC, through 10:42:08

The additional thirteen mathematical notes concern specified integer gates, lattice-valued actual-list operations and finite measurement protocols. Their stated hypotheses are essential. They do not establish a new physical law or the amplitude field of nature.

| Original research checkpoint | Claimed result and scope |
| --- | --- |
| 08:45:12, `3b3c92fd9d` | [Sharp leading tomography cost from one identity](2026-12-26-one-identity.md): the standard three-output gate determines the density matrix using one final list in `3d²/4+O(d)` applications. This is distinct from the least number of gate outputs. |
| 09:32:12, `ba14545d84639dd127aec2bfccfdb2eb640adf84` | [Five primitive outputs at odd discriminant](2026-12-26-odd.md), with [ternary fixed-denominator representation](2026-12-26-ternary.md) and [explicit −431 example](2026-12-26-five-example.md): the displayed relation a+2b=1 has a lossless five-output realization precisely at odd discriminant. This bounds the smallest forcing gate by five for such orders, not a characterization of all minimal gates. The −431 order already has a four-output gate. The ternary form input uses the cited spinor-genus/representation theorem. |
| 09:55–10:06 UTC, `9be7b68732`, `6b71ea3d377049b0696403332bc48d317b6e1c6e` | [Periodic returns](2026-12-26-periodic.md), [place tests](2026-12-26-periodic-places.md), [central powers](2026-12-26-central.md) and [one-occurrence copying](2026-12-26-central-copies.md). With the stated paired gates and nonsingular U having a central power, reproduce finite lists or remove invariant quotients using conserved positive forms and appropriate place conditions. Pure path atoms on a given list reflect copying from distinct positions, not merely a linear span. |
| 10:12:19, `0e9ea23cbdefdef9892055469fdff275b83347ec` | [Hyperbolic return theorem](2026-12-26-hyperbolic.md): finite existence/uniqueness decisions and real-algebraic specified readings when the return U is nonsingular, has no eigenvalues on the unit circle, and a positive power commutes with every mixed operator. No pairwise commutation of the mixed family is imposed. Its local p-adic arithmetic test uses decidability of Q_p (Macintyre quantifier elimination, with valuation and unit tests); the original relative link to the private arithmetic exposition is retained, but the external theorem is the mathematical input. |
| 10:17:19, `da0202f127b776149b315182d6dd1d830fc9502f`, and 10:29:27, `43cff1877202ae1b27def2a6248661581e6b9ffc` | [Uniform singleton copying](2026-12-26-width.md) and [central-power uniqueness including neutral places](2026-12-26-ties.md). Conserved-ray, simultaneous local vector and strict neutral-place expansion tests characterize uniqueness within the central-power class. Periodic returns have either zero or multiple laws. General effective joint-spectral-radius equality tests and arbitrary external noncentral noncommuting returns are not settled by the hyperbolic decision. |
| 10:20:27, `a7e9b3c1bfcfbf244f8527e0347b447e6d5fa763`, and 10:29:51, `06aa16af088f357aee5e81f56ae1cdaf2cfbd529` | [Noncommuting example](hyperbolic-examples.md) and [four mixed maps / ten outputs](hyperbolic-examples-small.md). Explicit two-coordinate mixed cubic gates have a unique Born reading even though each mixed map has a local bad direction. Rotating residue lines removes the simultaneous obstruction; a common bad direction gives a second law. |

**Fresh finite checks:** all four original Python scripts passed, run directly from exact source bytes with their already-public dependencies. [check_five_example.py](check_five_example.py) checks the five-output example and all three split-two reductions; [check_identity.py](check_identity.py) checks final-list ranks in dimensions 1–12 (137 applications for rank 144 in dimension twelve); [check_hyperbolic_examples.py](check_hyperbolic_examples.py) checks 292 mixed letters, 15 pairs of local lines and the common bad direction; [check_hyperbolic_small.py](check_hyperbolic_small.py) checks four mixed maps, every local direction at two and the scalar-return obstruction.

All seventeen new originals are exact Git blobs from Math snapshot `7d33ba0673d4e027c8ffe1d0657c0d049c215332`. [Source identities](../SOURCE-BLOBS.tsv) and [checksums](../SHA256SUMS) are updated. Earlier gate drafts are unchanged. These finite checks do not independently verify the universal arguments. No fresh Lean formalization is asserted. Exact minimum by arbitrary order and unrestricted external-return decision remain open.


## Fifth public continuation — 26 December 2026 UTC, through 12:38:43

The following are exact original mathematical notes, still research drafts under the stated actual-list axioms.

| Original source checkpoint UTC | Claimed advance and scope |
| --- | --- |
| 11:28:23–11:33:21, `3c869e40ca`, `4cabce3887` | [Noncentral hyperbolic lattice automorphism](2026-12-26-noncentral.md): uniqueness iff conserved-ray and copying tests pass, with finite decisions for each under unimodularity and hyperbolicity. [Eight-output noncentral gate](hyperbolic-examples-noncentral.md) forces the two-coordinate Born score on six integer counters without a commuting pure-return power. |
| 11:42:53, `78918fbbfb` | [Finite label balances](2026-12-26-ranks.md): existence of a general list law is equivalent to consistent finite positive balances and a ranked-weight rule; nonexistence is semidecidable for enumerable steps, not decided by a uniform finite support bound. |
| 11:54:57, `7fa2a458e5` | [Existence without commutation](2026-12-26-noncentral-existence.md): nonsingular hyperbolic return plus at least one full-rank mixed map permits a finite existence decision by conserved forms and local simple quotient tests. |
| 11:59:03–12:10:35, `047769e617`, `82ba392689`, `5ac2c2c7fc`, `2b87fe5675` | [Unit and contracting summands](partial-fitting.md) under stated local preservation assumptions; [rank-one line images](rank-one-lines.md) give a class with decidable existence, even with eventually pure probability not captured by a conserved quadratic form; [exchange of summands](partial-orbits.md) and [bounded menus of branching trees](branching.md) give finite sufficient copying/obstruction tests without invariant summands. Singular active leaves can suffice with an invertible reserve. This is not a general finite uniqueness decision for arbitrary mixed operators. |
| 12:38:43, `09e70d12e9` | [Forward images](forward-images.md): for arbitrary singular image lattices, existence requires a local decay, an infinite-place forward bound, or a positive semidefinite subinvariant form controlling all paths. For hyperbolic lattice automorphisms with expansion on every simple component at every infinite place, this yields a finite existence decision (including rational centers). This hypothesis is essential. |

**Fresh finite checks:** exact original [eight-output checker](check_hyperbolic_noncentral.py) confirmed Gram conservation and determinants; [partial-orbit checker](check_partial_orbits.py) confirmed all three Gram sums, integral determinants and two-step action at three; [rank-one checker](check_rank_one_lines.py) confirmed the finite-place exclusions and rational bounds (R_4>23/20), (R_5<7/10). These are finite tests, not a full independent proof audit or Lean verification.

All nine new Markdown proofs and three checker files are exact Math blobs from snapshot `5c4d7833eec64c3614aa95c1365febabb65be841`; [source identities](../SOURCE-BLOBS.tsv) and [checksums](../SHA256SUMS). The previous editions and Lean certificate remain unchanged. Some original navigation links refer to private handoffs or earlier mathematical exposition; those navigation documents are not published. The exact per-order scalar minimum and the unrestricted noncentral, nonunit return problem remain open. No physical Born-rule or amplitude-field derivation is claimed beyond the explicit list axioms.

## Sixth public continuation — 26 December 2026 UTC through 14:41:37

These notes continue the classification of **specified finite integer gate models**. They are exact original proof notes in the same research program; they neither deduce the operational axioms from physics nor resolve arbitrary noncentral returns.

| Original checkpoint | Result and limitations |
| --- | --- |
| 12:44 UTC, `3d3fe71978` | [One mixed hyperplane](one-hyperplane.md): with a nonsingular hyperbolic return, full rational algebra and one mixed hyperplane image, an effective existence decision includes every return dropping image rank. On the specified twelve counters, the transition is between exponents six and seven. |
| 12:55 UTC, `51a94e93f9` | [Moving hyperplane spectrum](hyperplane-spectrum.md): a spectral-radius test at infinite places controls quadratic surplus, with an infinite-pencil alternative or avoided lines. One hyperplane with extra lines is covered by the subsequent line test; arbitrary additional mixed ranks require the stated conditions. |
| 13:00 UTC, `27cdfc6652` | [Integer-time orbit tests](integer-orbit-tests.md): conditional on the cited effective Skolem zero-set theorem, arbitrary additional line contacts in the moving-hyperplane model can be decided in both time directions. Two singular mixed maps also realize the two-sided rational recurrence-zero test; an example can have its only contact at an arbitrarily late negative time. |
| 13:06 UTC, `946dcd99b8` | [Separate images](separate-images.md): one full-rank return to the mixed image suffices with arbitrary extra line images; restricting inputs in sequence yields a finite certificate for several higher-rank mixed maps, including independent kernel lines in dimension three. |
| 13:09 UTC, `618d93c81b` | [Nonquadratic images](nonquadratic-images.md): an exact functional criterion in the one nonperiodic hyperplane setting asks for the *sum* of nonnegative surpluses to be quadratic, not each term separately. Equal and unequal scaling examples have the same images and kernels but opposite existence outcomes. |
| 13:32 UTC, `cd1d2d93b1` | [Shared-kernel convolution](shared-kernel.md): if the relative maps are similarities and their group separates all contact points, the weighted group-algebra sum in the common-kernel setting must lack a right inverse in ℓ¹ after the finite place tests. On the exhibited six-counter and free-generator families the criterion compares the largest weight with the sum of the others; existence uses nonquadratic surplus. |
| 13:37 UTC, `b6d05bf9f1` | [Relative powers](relative-powers.md): with the stipulated hyperplane orbit and common kernel, maps given by powers of a relative transformation reduce to a polynomial-root annulus test, sufficient under the stated contact-ratio condition including endpoints. The specified six-counter two-letter test is `−h≤l≤h`; the commuting continuation uses a joint convex hull. |

### Verification and source identity

The five new original Python checkers were freshly executed from exact bytes, with assertions enabled:

- [check_one_hyperplane.py](check_one_hyperplane.py): m≤6 fails the eigenvalue bound, m≥7 contracts; nine positive rational entrywise gaps.
- [check_integer_orbits.py](check_integer_orbits.py): algebra dimension 27 and two-sided hits for h=1, 1000, 1000000; paired delta=1 examples have no hits.
- [check_nonquadratic_images.py](check_nonquadratic_images.py): 1331 image pairs, strict contraction and failed parallelogram identity.
- [check_shared_kernel.py](check_shared_kernel.py): conjugate contacts, integral rotations, free generators and phases.
- [check_relative_powers.py](check_relative_powers.py): contact width, annulus endpoints and two-sided complex phases.

Seven new notes and five checkers are exact Math blobs from snapshot `18732d6e387aba63164cdbca12144ac2569bd4f2`; [source identities](../SOURCE-BLOBS.tsv) and [checksums](../SHA256SUMS). The integer-time note's external Skolem theorem is a cited mathematical input, not proved by the finite checks. Some original navigation links target a private repository map rather than a public document. No change to old Lean evidence, independent full written audit, physical amplitude selection, or general arbitrary-return decision is claimed.

## Seventh public continuation — 26 December 2026 UTC, through 16:41:32

**New sharp output classification under the stated single-gate and list axioms.** [The four-or-six theorem](four-or-six.md#the-output-theorem), original 16:35:31 UTC, Math `7869791c0b4c0635c52d3f3c0c5c0074d7ce4866`, proves that the only possible scalar minima are **three, four and six**, all realized. The finite [test modulo four](four-at-two.md#a-test-modulo-four) gives exactly six on failure. On passage an explicit shape $R=(w-3z,z)$ with $w=(1,1,2,2)^t$ admits four-output forcing of scalar and coordinate-root laws. The preceding [at-most-five construction](five-or-six.md#the-classification) remains as a proof dependency, but its upper bound is superseded; a five-output gate is possible, never minimal. A passing order has minimum exactly four if its discriminant shares a prime with six or two splits completely. Else the [three-output codifferent criterion](2026-12-26-three-orders.md#the-order-criterion) still needs a negative stopping test. The paired integral lattice rotation along a common quadratic torus uses joint equidistribution without an effective first-hit estimate. The explicit examples and finite checks are not a substitute for that argument.

**Separate general list-law decision obstruction.** [Sixteen counters](odd-relations.md#one-variable-matrix), original 15:37:08 UTC (`745c1ff34f`), gives co-r.e.-complete existence under computable many-one reductions for an external fixed hyperbolic lattice automorphism, fixed number of mixed matrices, fixed rational images and kernels, and one varying mixed matrix with fixed integral image; rank at most eight over the rationals. The [common-image and common-kernel version](one-image-undecidable.md#one-fixed-lattice-of-possible-mixed-outputs), original 15:47:28 UTC (`5a031d18c5`), gives the same classification on **26 counters**, with one common integral image of rank eight, only one varying matrix, and five fixed projective contacts with free disjoint orbits. The alternatives are no law or multiple laws, not uniqueness. The arguments use odd relations in products of free groups and group convolution; no regularity of the probability law is assumed. This does not assert undecidability for the restricted common-hyperplane family or single lossless cubic gate forcing problem.

### Fresh finite checks and provenance

Exact newly transferred source files at Math snapshot `fb9f9178b60ba58577a49976c20d8db55713df13`. All five original scripts freshly executed with assertions enabled: [modulo-four lifts](check_four_at_two.py) (three étale types, 16 obstructions, 48 unique 18-bit lifts); [five-output reflection](check_five_or_six.py) (1,536 reflection tests, two examples in discriminant −556); [four-output gates](check_four_or_six.py) (integral tensor extensions, local Gram, adjugate, rational rotation and discriminants −23 and −556); [16-counter identities](check_odd_relations.py) (units, marker projections, sample odd relation, finite differences, uniform spectral bound); [26-counter identities](check_one_image_undecidable.py) (20 signed contacts, high 5-adic valuations, quotient leading ranks and fifth marker). These are finite algebraic checks, not a decision oracle, an analytic equidistribution proof or an independent review of undecidability. No new Lean proof or physical derivation. Exact source manifest and hashes remain linked above.

## Eighth public continuation — 26 December 2026 UTC, through 18:41:29

These are research drafts about stipulated mathematical list experiments, not derivations of physical axioms. The classification of possible scalar minima as 3, 4 or 6 is unchanged.

- [Common moving hyperplane](common-hyperplane-undecidable.md#result), original 17:02:15 UTC (`e9fd3e664c`): list-law existence is co-r.e.-complete even with a common hyperplane image and common complementary kernel line, fixed hyperbolic return and at most fifteen distinct varying mixed matrices. The relative maps preserve one contracting-place metric. The first construction uses 1,400 integer counters.
- [Ten-counter construction](ten-counter-hyperplane.md#the-theorem), original 17:20:08 UTC (`e91f0ad992`): a different interpolation with two metrics gives the same decision obstruction on **ten integer counters**, over a quadratic field, with a fixed hyperbolic lattice return, one common hyperplane image and complementary kernel line, and at most four distinct varying mixed matrices. The common-metric variant uses twenty counters. The alternatives are no laws or multiple laws. This is not a one-varying-matrix result for the common hyperplane, or undecidability of three-output cubic-order forcing.
- [Two subtrees](two-subtrees.md#the-decision), original 17:23:24 UTC (`1c0ccfb1b8`): in the specified nonsingular hyperbolic regime with an invertible mixed letter, the root compatibility condition is finite; a pair of subtrees repairs the copying argument. The stated local reverse conditions remain essential for the full decision; there is no unrestricted external-return theorem.
- [Fixed-order three-output candidate reduction](dual-cubic.md#from-six-coefficients-to-three-integers), original 16:57:43 UTC (`9804e2b98e`): for fixed mixed cubic order and primitive two-input direction with both entries nonzero, nonzero points of the ternary norm-plus-trace equation on the trace-dual lattice give candidates. Two congruences recover the coefficient order, and every indicated bad-prime support test must pass. This is a candidate parametrization, not a terminating three-versus-four decision. The core theorem, proof and bounded support test are reproduced verbatim with an intervening comparison with other methods deliberately omitted. The resulting public excerpt is not an exact copy of the full private note; its SHA-256 is recorded in the checksums.
- [Varying-field directions](all-directions.md#realization-theorem), same original checkpoint: the compatible primitive input and output vectors of equal squared length can be realized as the mixed cubic field varies; the theorem allows squarefree discriminant, maximal coefficient order, and prescribed inert primes. This does not decide existence on a fixed input order.

**Fresh finite checks.** All four accompanying original scripts passed using the exact source bytes and assertion-enabled Python: [common hyperplane](check_common_hyperplane.py) (cycle 29, 351 determinant patterns with at least two singletons, exact shear/field projections), [ten counters](check_ten_counter.py) (15 residue patterns, 256 inverse coefficients, 24 permutation terms and symbolic identities), [two subtrees](check_two_subtrees.py) (Gram, determinant, residue field and local basis), and [dual cubic](check_dual_cubic.py) (three exact table/order examples with indices 1, 7, 125 and contents 1, 1, 5, identities and supports). These are finite checks, not full independent written-proof review, a formal undecidability audit or Lean validation. All other new mathematical files are exact originals; see the exact source registry for the eight exact new files and the separate checksums. No private handoff or unrelated material is packaged. Source pin `819a4e54b78d9cece8a2a90b58d3def70abfb1c3`.

## Ninth public continuation — 26 December 2026 UTC through 20:41:55

The exact [one-entry construction](one-slot-hyperplane.md) and [contact interpolation](one-slot-interpolation.md) are sharpened in [ten counters, one variable entry](ten-counter-one-entry.md) and [one varying occurrence on ten counters](one-on-ten.md) (original source note checkpoint `68924d03d8`). The stipulated external-return integer-gate **list-law existence problem** is claimed co-r.e.-complete with a single varying mixed map occurrence, coefficient one, on ten counters; there is a common moving hyperplane and complementary kernel over a quadratic field, fixed integral lattice return, and opposite spectral radii. With one fixed positive metric preserved by relative maps at each contracting place the dimension is twenty. The [weighted contact lemma](weighted-contacts.md) supplies a separate operator proof allowing a positive algebraic reflection weight. This sharpens the previous four-varying-matrix ten-counter construction, not a claim about arbitrary physical gate measurements or the Born-rule derivation. The distinct fixed mixed cubic order three-output candidate reduction remains a candidate parametrization and does not decide three versus four.

Fresh assertion-enabled Python checks passed: [one slot](check_one_slot.py) (16 finite lifts, 64 coefficient pairs, 4,032 differences, 15 contact patterns), [ten one](check_ten_one.py) (207 contact patterns, 64 coefficient pairs, dihedral similarities), [one on ten](check_one_on_ten.py) (207 patterns, 99 completed rows, inverse bound 4; exact quadratic actions and symbolic quotient). All eight new source files exactly match source snapshot `a4ef9a0ccba50b4703186802d6ab6147781b07ed`. See [source registry](../SOURCE-BLOBS.tsv) and [checksums](../SHA256SUMS). No full independent written-proof audit, Lean proof, or physical interpretation established.

## Tenth public continuation — 27 December 2026 UTC through 01:45:10

**Public research drafts, 27 December UTC.** Original source `36426f0cbaee9494e1382649cd82dfae30f4f10d` (02:42:22 UTC), with the precise development checkpoints below. These are mathematical classifications of specified gates and list/circuit axioms, not additional physical assumptions or a proof of those assumptions. The original Lean certificate does not formalize them.

| Original date UTC, source commit | New written proof |
| --- | --- |
| 01:34:42, `f5730a39ad2288c3c051e1b8ca119e30e1518d03` | [Aggregate conservation](aggregate-conservation.md): for repeatable substitutions with disjoint commutation and splittable labels, testing an operated total plus a parallel combined split total forces preservation of every untouched probability; either inequality direction suffices with the single total tested. Under bounded arities and finite-list size the imperfect equality tests give a sharp $1/\log(1/\epsilon)$ spectator-probability stability order, not a full quantitative distance to Born. The note constructs a counterexample with only the single test even for two-slot unitaries. |
| 01:43:47, `1e1fd5e555a297a4e76d86e9640bb4e03ef9563d` | [Causal histories](causal-histories.md): for the specified cubic three-output gate and histories identified only by interchanging adjacent independent operations, equal simultaneous labels and one aggregate conservation test force vector Born. Matrix histories are classified by compatible Hermitian forms. From a single identity matrix, two independent density matrices remain, one per first input slot; a comparison of $d^2-1$ probabilities at one common final list forces equality. |
| 01:45:10, `79432ef94db2fe129e3a0f10cdc3924a7a1d37f1` | [Menu duplicates](menu-duplicates.md): finite mixed cubic scalar menus have the same forcing classification even with circuit memory. The duplicate-column/deterministic-list dichotomy uses tests A and B1; the actual forcing equivalence requires exclusion of A and **full** B with a mixed row. For infinite menus with a mixed row, finite forcing submenu or a counterlaw on the descendants of (1). |

All mathematical source dependencies explicitly linked or imported by these notes/checkers were verified already-public and source-matched: [all paired](2026-12-26-all-paired.md), [three vector](2026-12-26-three-vector.md), [three sharp](2026-12-26-three-sharp.md), [one identity](2026-12-26-one-identity.md), [all menus](2026-12-26-all-menus.md), `check_identity.py`, `check_three_vector.py`, `check_menus.py`. The exact original note headers also link a private working handoff; that navigation document is not published. The mathematical statements, proofs and executable dependencies are included.

### Fresh finite replay

- [check_aggregate.py](check_aggregate.py): 2,044 exact binary pair and 210 exact unitary pair tests.
- [check_causal_histories.py](check_causal_histories.py): scalar twins, minors and both common-final-list experiments in dimensions 1–12.
- [check_menu_duplicates.py](check_menu_duplicates.py): eight exact pure-word duplicate forests and the mixed B example.

The tests do not replace the all-circuit or infinite-menu proofs. Exact source hashes in [SOURCE-BLOBS.tsv](../SOURCE-BLOBS.tsv). No unpublished three-output arithmetic frontier, private handoff or imported material is included. The fixed-order scalar 3-vs-4 minimum criterion is unresolved.


## Eleventh public continuation — 27 December 2026 UTC through 04:42:12

Exact source snapshot `efda039a7376c42c8fdf0dda249317fec3a9b50c`. [Absolute stability](stability.md) shows absolute errors need not yield stable Born probabilities and characterizes uniform stability of starts under its finite projective/Gram-space cover assumptions. [Relative theorem](relative.md) proves the sharp total-variation order $\Theta_d(\min(1,\delta\log n))$ with full relative comparisons, independent of arithmetic heights and circuit depth. [Relative aggregate](relative-aggregate.md) replaces the individual untouched tests by one simultaneous operated-total plus disjoint splitting comparison; [aggregate memory](aggregate-memory.md) handles circuit histories. [Matched generations](matched-generations.md) sharpens the combined relative criterion for history laws to the same $\min(1,\delta\log n)$ total-variation order, under the stated probability, equal-label, null and interchange conventions. The relative logarithmic-odds conclusion needs full comparisons, not just the combined mass. The single gate's operated total **alone** is not established sufficient by this continuation. This is mathematical stability under list/gate hypotheses, not a physical derivation or a new Lean proof.

Exact checkers: [stability](check_stability.py), [relative](check_relative.py), [relative aggregate](check_relative_aggregate.py), [aggregate memory](check_aggregate_memory.py), [matched generations](check_matched_generations.py). Source identities checked; no fresh independent analytic, finite or Lean run asserted. All substantive direct gate dependencies in these notes match already public exact files. Prior versions and scope preserved; explicitly held results are not transferred.


## Twelfth public continuation — 27 December 2026 UTC through 06:42:18

Jason Gray and Nick Etz · Eidetic Arithmetic research programme. Source snapshot `25748f58a23ec076830c06a9d3981af0fd1a87bb`. These mathematical drafts keep the single operated gate-total conservation, simultaneous identical-label reading, free-zero and disjoint interchange conventions. The unrestricted single-total problem is still open.

- [Single cubes](single-cubes.md): bounded order of joint dependence on disjoint gates suffices, and a failure would admit nested nonzero differences of arbitrarily high order.
- [Disjoint total](disjoint-total.md), [vector extremes](vector-extreme.md), [mixed erasures](mixed-erasures.md): the mixed-gate proof removes the common unary kernel, giving Born uniqueness for **every fixed finite-dimensional commuting counter**, including transient states and erasures, under the specified gate/circuit axioms, without parallel total comparisons. [Unary protection](mixed-erasures.md#protecting-spectators-only-under-unary-splits) uses spectator protection on unary gates alone.
- [Exchange](exchange.md): arbitrary dependence on counts of all three gate types is permitted with bounded dependence on which gates; [unary orders](unary-orders.md) allows bounded disjoint differences and periods on unary splits alone, no restriction on mixed spectator changes. These are exact results under stated hypotheses, not the one-total law without any spectator structure, not a physical derivation, and not a Lean extension.

Six exact checkers: [single cubes](check_single_cubes.py), [disjoint total](check_disjoint_total.py), [vector extremes](check_vector_extreme.py), [mixed erasures](check_mixed_erasures.py), [exchange](check_exchange.py), [unary orders](check_unary_orders.py). These retain original imports. Existing proofs in matched generations, causal histories, three-sharp, relative and other local notes are already public. Private handoff navigation is not published. Source provenance and exact pre-credit copies are recorded in [source credit ledger](../../SOURCE-CREDIT-2026-12-27-0642.tsv), [source registry](../SOURCE-BLOBS.tsv) and checksums. No fresh independent proof or finite replay claimed.

**Fresh independent finite replay after the source transfer.** All six checkers ran with Python assertions enabled: 80 complement and 7 normalized tilt cubes; 18 erasing identities, 21 incidence identities and 36 matrix cubes; 12 slope identities, 2,302 signed orientations, 3,012 ordered block pairs, 9,494 high-corner evaluations and 44,640 unary noncollisions; 77 basis gate identities, 4 planar steps, 45/44 scalar and 7/9 support-return comparisons; 343 gate differences, 8,120 exchange cancellations and 6,119 injection averages; strip rotations [2, 8, 24, 64, 160, 384] and 251 two-coordinate comparisons. All passed. This does not independently audit the analytic or all-circuit proofs.


## Thirteenth public continuation — 27 December 2026 UTC, 08:31

Jason Gray and Nick Etz · source `b71a940e35119edcd0ad578a45dc7c83e4923d1b`. [Unary phases](unary-orders.md), [plane phase](plane-phase.md), [arbitrary multipliers](unary-skew.md), [pairs](unary-pairs.md), [density](unary-density.md), [Markov bridge argument](unary-bridges.md), [two slot multipliers](unary-slots.md), and [unary exchanges](unary-exchanges.md) strengthen the exact one-operated-total theorem. **Arbitrary finite products of unary disjoint differences with independent slot multipliers and arbitrary multiplicities suffice in every vector dimension**. Fixed finite commuting unary counters follow, with no restriction on mixed spectator changes. Bounded unary exchanges also suffice when the memory is an arbitrary function of the counts of the two unary types, given bounded individual-choice degree. Every non-Born law would have a full-degree balanced slice somewhere in its future histories. All remain under the specified cubic integer gate, zero, simultaneous equality, interchange and single-total conventions; unrestricted one-total uniqueness without any spectator condition is not established. Five exact new verifier scripts accompany these notes; prior finite check replay above concerns only the earlier package. No fresh all-circuit or Lean proof audit asserted.

**Fresh finite replay after this continuation:** all five new assertion-enabled checks passed. Plane phase: 120 large-height corner inequalities, 223/87,718 normalized nonzero vectors; skew: seven rows and degrees [6,6,5,5]; bridges: (1,296 paths, 2,184 changed preparations, 3,920 nonzero bridge differences); slot comparison: 194 rows, 183 columns, rank 179, 29 pairings; exchange: 117 matching-endpoint paths, 230 rows, 171 columns, specialized ranks [171,171]. This tests finite calculations and does not audit the all-circuit proof.


## Scalar single-total preparations, 27 December 2026 UTC (10:42:08 source pin)

Jason Gray and Nick Etz, research notes with OpenAI Codex assistance. Exact source pin `528505190a3273b96715814a7986933d5d4a7eae`. [Active pairings](active-pairings.md) and [anchored frontiers](anchored-frontiers.md) prepare a deficit under arbitrary companion labels; [modular deficits](modular-deficits.md) prescribe residues away from the exceptional norm-three prime; [generating pairs](generating-pairs.md) find a deficient member and partners generating the full ideal; [negative generating pairs](negative-generating-pairs.md) force a strictly deficient operated total on a generating pair. [Disjoint pair trials](disjoint-pair-trials.md) approach the infimum on independent scaled prescribed pairs. This reduces the single-total Born-law problem to a sharper one-sided inequality; that inequality itself, unrestricted history-dependent Born law and physical derivation remain open. Four exact checkers passed freshly; no full proof or Lean audit.

**check_generating_pairs**

```
normalization certificates 1299
unit multiples at the exceptional prime 98
partner tests 192
```

**check_negative_generating_pairs**

```
pairs in the field of order eight 64
finite-field suitability tests 4950
two-family counts 9752
two signed certificates, 1000 induction levels and all unary targets through 99
```

**check_modular_deficits**

```
modulus, primitive pairs, maximum distance 2 63 6
modulus, primitive pairs, maximum distance 4 4032 11
modulus, primitive pairs, maximum distance 5 15624 12
catalogue tests 5240
count configurations 9072
```

**check_disjoint_pair_trials**

```
729 conjugations and norms, 27 boxes, maximum coefficient bound 17
longest of 300 exact divisions to a generator 8
four mixed returns and all 6561 corners of a ternary unary cube
```
