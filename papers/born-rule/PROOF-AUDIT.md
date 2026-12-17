# Proof audit: The Born Rule from Cubic Arithmetic

Numbers refer to the compiled paper. Lean names are in the namespace `BornRuleFromArithmetic`. Declarations marked * are in `BornRuleSupplement.lean`, and the others are in `BornRuleFromArithmetic.lean`.

- **[L]** Checked in [Lean](../../Lean/) (Lean 4.36.0, Mathlib v4.36.0), with dependencies only on `propext`, `Classical.choice`, and `Quot.sound`.
- **[W]** Written in the paper only.

## Claims

| Claim | Status | Lean |
| --- | --- | --- |
| Theorem 2.1, the scalar inequality | [L] | `real_splitting_sign_obstruction` |
| Theorem 2.1, the statement on cubics | [L] | `real_splitting_not_nonneg`* |
| Theorem 2.2 | [L] | `cubicNorm_factorization`, `cubicNorm_nonneg` |
| Lemma 2.3 | [L] | `cubicNorm_qToR_eq_zero`, `σ_ne_zero_of_ne_zero`, `τ_normSq_pos_of_ne_zero` |
| Theorem 3.1 | [L] | `balancedScore_expansion` |
| Theorem 3.2 | [L] | `splitter_normSq_values`, `splitter_normSq_sum`, `splitter_cross_sum`, `splitter_conserves_balancedScore`, `splitter_left_inverse` |
| Theorem 4.1 and the properties of H_* before it | [L] | `stationary_metric_ray`, `Hstar_quadForm`, `Hstar_stationary` |
| Lemma 5.1 | [L] | `isRatGram_normSq_sub_rankOne`, `isRatPosDef_dominates_gram` |
| Theorem 5.2 | [L] | `twoStep_det`, `twoStep_gram_posDef` |
| Definition 6.1 | [L] | `NativeProbLaw` |
| Theorem 6.3 | [L] | `born_rule_uniqueness` |
| Theorem 6.4 | [L] | `bornRule_isValid` |
| Theorem 6.5 | [L] | `realEmbeddingRule_axioms`*, `realEmbeddingRule_countermodel`, `realEmbeddingRule_not_law`* |
| Remark 6.2, Gram-block invariance as orthogonal mixing (not used in any proof) | [W] | |

## Differences in form

- The theorem numbers in the comments of `BornRuleFromArithmetic.lean` run from 1 to 8 and are not those of the paper.
- "Strictly positive definite" is `IsRatPosDef`, the definition used in Section 5.
- `bornRule_isValid` is a term of the structure `NativeProbLaw` whose probabilities are those of the Born rule.
- `realEmbeddingRule_not_law` says that no term of `NativeProbLaw` has the probabilities of the real-embedding rule. With `realEmbeddingRule_axioms`, this means that splitter invariance fails.
