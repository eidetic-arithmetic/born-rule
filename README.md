# The Born rule from cubic arithmetic

A paper and Lean formalization on a uniqueness theorem for the Born rule, with amplitudes in the cubic field $\mathbb Q(\sqrt[3]{2})$.

Jason Gray.

[Read the paper (PDF)](papers/born-rule/Born-Rule-from-Cubic-Arithmetic.pdf) · [LaTeX source](papers/born-rule/Born-Rule-from-Cubic-Arithmetic.tex) · [Proof audit](papers/born-rule/PROOF-AUDIT.md)

## The result

Let $K=\mathbb Q(\sqrt[3]{2})$, written as $\mathbb Q^3$ in the basis $1,\sqrt[3]{2},\sqrt[3]{4}$. It has one real embedding $\sigma$ and one pair of complex embeddings $\tau,\bar\tau$, and its norm is $N(x)=\sigma(x)\,|\tau(x)|^2$. A probability law assigns to each finite list $x=(x_1,\dots,x_h)$ in $K$, not all zero, probabilities $P(x)_1,\dots,P(x)_h$ with sum 1. Two conditions are imposed.

- **Gram-block invariance.** The total probability of a block of entries depends only on the rational matrix $\sum x_ix_i^t$ of the block and the same matrix of the whole list.
- **Splitter invariance.** Replacing some entries $x_i$ by the pairs $(ux_i,vx_i)$, for the fixed integers $u=2+2\sqrt[3]{2}+\sqrt[3]{4}$ and $v=3+2\sqrt[3]{2}+2\sqrt[3]{4}$ of $K$, splits the probability of $x_i$ between the two new entries and leaves the others unchanged.

**Theorem.** The only such law is the Born rule, $P(x)_i=|\tau(x_i)|^2/\sum_j|\tau(x_j)|^2$.

The splitter satisfies $|\tau(u)|^2+|\tau(v)|^2=1$. The main step is that the corresponding equation $U^tHU+V^tHV=H$, with integer matrices $U$ and $V$, has exactly one ray of positive semidefinite solutions, spanned by the form $|\tau(x)|^2$. Splitter invariance cannot be dropped: the rule $\sigma(x_i)^2/\sum_j\sigma(x_j)^2$ satisfies the first condition. Moreover, fixing $(U,V)$ is not necessary: invariance under one algebraic binary splitter in $K$ with nonzero imaginary cross term, fixed across all lists, forces $P$ globally to be either $\sigma^2$ or $|\tau|^2$, and operational balanced approximate phase quadrature on $\mathbb Q^3$ selects the Born rule uniquely.

Continuity and phase invariance are not assumed.

## Scope and correction notice — December 24, 2026

The uniqueness theorems are conditional on the specified field and the operational invariances. Three qualifications to the archived manuscript are important:

- **Abstract and §2 (field selection).** The real-splitting sign obstruction of Theorem 2.1 excludes a product of three independent real linear factors near the specified singular ray. It does not show that an arbitrary locally nonnegative rational homogeneous cubic must be a number-field norm. For example, $t(x^2+y^2)+x^3=(t+x)x^2+ty^2$ is nonnegative near the positive $t$-axis, singular on it, and does not split into three complex linear factors: its coefficients in $t$ are coprime in $\mathbb C[x,y]$, so this degree-one polynomial in $t$ is irreducible. Even $t(x^2+y^2)$, which does split over $\mathbb C$, vanishes at nonzero rational vectors and therefore cannot be a cubic field norm in rational basis coordinates. The sign obstruction motivates the choice of a signature-$(1,1)$ field; the paper takes $K=\mathbb Q(\sqrt[3]{2})$ as input. This does not change Theorems 2.1–2.3 or the conditional uniqueness theorem.
- **Theorem 7.6 (existential splitter).** The reference to both numbered items of Definition 6.1 should instead refer to normalization, nonnegativity and item 1 (Gram-block invariance). In place of the original fixed integral splitter of item 2, there must exist **one pair** $u',v'\in K$, with $\operatorname{Im}(\overline{\tau(u')}\tau(v'))\ne0$, for which the block-splitting identities hold for every split and untouched block. The pair is fixed across all lists, not chosen separately for each list and not required to range over all pairs. Under these hypotheses the real/complex dichotomy holds; the additional operational balanced approximate phase-quadrature condition selects the complex formula. This is the statement of the archived Lean declarations `PreSplitterProbLaw`, `HasMatrixSplitterInvariance`, `born_or_real_dichotomy_of_any_nonrational_splitter`, and `born_rule_uniqueness_existential`.
- **§7, deformed weights.** Set $w_{p,\alpha}(0)=0$; for $x\ne0$ use $w_{p,\alpha}(x)=|\tau(x)|^2|N(x)|_p^\alpha$. This avoids an undefined negative power at a zero outcome. For $p\ge5$, the two splitter norms $4,3$ are $p$-adic units and the off-zero weight conserves under the splitter. At $p=5,\alpha=-1$, the scalar list $(1,5,0)$ has unnormalized weights $(1,3125,0)$; replacing the entry $5$ by twenty-five entries $1$ keeps the Gram sum but changes its event weight. This is a prose counterexample to dropping Gram-block invariance, not an additional numbered or formally checked theorem.

The archived PDF, TeX, Lean sources and releases are unchanged; the notice corrects the scope and interpretation of the text, not the formal conditional uniqueness proof. No fresh Lean replay is asserted.

## Main formal statements

| Paper | Lean declarations |
| --- | --- |
| Theorem 4.1 — the stationary ray | `stationary_metric_ray` |
| Theorem 6.3 — uniqueness | `born_rule_uniqueness` |
| Theorem 6.4 — existence | `bornRule_isValid` |
| Theorem 6.5 — the rule that satisfies only the first condition | `realEmbeddingRule_axioms`, `realEmbeddingRule_countermodel`, `realEmbeddingRule_not_law` |
| Theorem 7.3 — balanced approximate phase quadrature on $\mathbb Q^3$ | `balanced_approx_quadrature_separates_tau_from_sigma` |
| Theorem 7.4 — existential nonrational splitter ray dichotomy | `any_nonrational_splitter_stationary_dichotomy`, `born_ray_of_any_nonrational_splitter_and_quadrature` |
| Theorem 7.6 — existential-splitter Born rule uniqueness | `born_or_real_dichotomy_of_any_nonrational_splitter`, `born_rule_uniqueness_existential` |

Every numbered theorem and lemma is formalized, in Lean 4.36.0 with Mathlib v4.36.0. The [axiom audit](Lean/AXIOM-AUDIT.txt) covers 34 declarations, which depend only on propositional extensionality, classical choice, and quotient soundness. The [proof audit](papers/born-rule/PROOF-AUDIT.md) gives the Lean name of each claim and the two remarks that are not formalized.

## Reproduce

Install [elan](https://github.com/leanprover/elan). From the repository root, the following checks file integrity, builds the library, and compares the axiom dependencies with the recorded audit.

```sh
bash scripts/verify.sh
```

The script prints the directory that holds its logs. Set `VERIFY_LOG_DIR` to choose it. To skip Lean and run only the integrity check, use `bash scripts/verify.sh --checks-only`.

For the Lean build alone:

```sh
cd Lean
lake exe cache get
lake build
lake env lean Audit.lean
```

To build the manuscript:

```sh
cd papers/born-rule
latexmk -pdf -halt-on-error Born-Rule-from-Cubic-Arithmetic.tex
```

## Physics work in progress

**Research-programme credit for the current drafts: Jason Gray and Nick Etz (Eidetic Arithmetic).** The original Born-rule paper above retains its original Jason Gray byline. See [credit-edition provenance](work-in-progress/ATTRIBUTION-EDITION.tsv).

The folder [work-in-progress](work-in-progress/) holds unfinished physics drafts: random Ising systems, PPT entanglement, quantum dynamics, paper 23 of the Math repository, de Sitter witnesses, and [Spectral Faithfulness under Arithmetic Refinement](work-in-progress/spectral-faithfulness/) and its [Spectral Transfer companion manuscripts and audit](work-in-progress/spectral-transfer/). The [BFSS scattering research drafts](work-in-progress/bfss-scattering/) give the fixed-size matrix-scattering proof program and the iterated continuum coefficient; the [critical Ising amplitude companion](https://github.com/eidetic-arithmetic/infinite-randomness-quantum-ising-criticality/tree/main/research-drafts/critical-correlation-amplitudes) is in the dedicated Ising repository. They are separate from this paper, are not part of its Lean, and have not been verified.

The [quantum-readout draft](work-in-progress/quantum-readout/) investigates a rational local detector with a noncomputable eventual-click probability and a finite-report obstruction. It is a separate mathematical model, not a physical halting oracle. The [compact-state](work-in-progress/de-sitter-witnesses/compact-charged-state/) and [gate stability](work-in-progress/cubic-field-recognition/gate-next/) drafts have further dated continuations.

## License

The Lean formalization and code are distributed under the [MIT License](LICENSE). The manuscript (PDF and LaTeX source) is distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
