# One reading for a timing error and the precision needed for a whole law

**Research draft — December 24, 2026.** Jason Gray.

[Manuscript (PDF)](record-precision.pdf) · [LaTeX source](record-precision.tex) · [Checks](verify.py) · [Public copy of the two-date law](dependencies/record-quotient.tex) · [Source provenance](SOURCE-BLOBS.tsv) · [Checksums](SHA256SUMS)

## Model and scope

The manuscript works in the limiting two-date inverse problem of G435–G436, **not** a new derivation of a physical model. The graph is finite, connected and oriented without charged matter; the cycle quotient is $Q=\mathbb F_5^b$, $N=5^b$, $b\ge1$. It takes the fresh joint pure weak-record expansion, real Gram terms, a common mesh index and the Fourier reader as inputs. The readings are bounded continuous gauge-invariant limiting matrix elements at the first mesh slice **of the completed run** and its endpoint, at fixed duration $T>0$. The nearest-lift transfer is $e^{-TH_0}$ for the compact groups in the paper, with bounded nonnegative projective potential. Visible nonnegative rates are invariant under negation and the shear $(w,u)\mapsto(w+u,u)$.

## Mathematical results

- **Single uncalibrated timing test:** assuming zero signal for every law with no timing jumps, Theorem 2.1 gives the exact supremum of the worst-case signal over timing masses at least $\beta>0$, $Z(N+1)p_*(T\beta)/(4N)$. One fixed continuous nonnegative pair can approach the bound; the proof combines two finite cuts inside one invariant-median construction.
- **Full recovery:** Theorem 3.1 gives the exact required real-signal count $(N-1)/2+N(N-1)/10$ with known baseline, even for adaptive choices. With individual character queries, $b$ suffice and are necessary for timing detection alone. The paper treats errors in the raw signal and its calibration before division.
- **Calibration and sparse recovery:** lower bounds use block determinants and cycle traces. With a known sparsity limit and minimum positive atomic mass, Theorem 6.1 recovers support and approximates rates using deterministic short transforms; the query saving does not remove raw-signal attenuation.
- **Free cycle at fixed time:** Theorem 7.1 establishes the order $e^{-Tme_*}$ of the tolerable absolute error for full rate recovery as the cycle length $m$ grows, given a fixed positive total-rate bound and sufficiently small fixed rate-error target. The impossibility bound allows any number of adaptive queries.

The actual finite apparatus, preparation cost, finite-mesh bias, repetitions for a confidence bound and dynamics selected by nature are not derived here. No full independent audit or Lean formalization is claimed.

## Reproduce the finite calculation

With Python 3 and NumPy:

```sh
python3 -B verify.py
python3 -B dependencies/record_quotient.py
sha256sum -c SHA256SUMS
```

The first checks all 625 labels, rank 72 modulo 11, 13 calibrations, lifts, exact and four modeled error patterns for 146 admissible laws, single-character indistinguishability, and the archived [triangle table](triangles.csv). The second tests the predecessor's visible-quotient enumeration and inverse transform. Fresh execution of the exact checker bodies against the exact archived table passed (see [output](VERIFY-REPLAY.txt)). For a custom law, run `python3 -B verify.py --rates atoms.csv --out new.csv`, with columns `w0,w1,u0,u1,mass` and every symmetry partner included.

At the archived block-group two-triangle instance (free model, $T=1$, total rate at most one, each positive atom at least 0.01), full recovery needs 72 character signals and at most 13 separate calibrations; the sufficient error is 0.00006 per raw element. Timing alone needs two individual character signals, or a single mixed continuous test with no reference. These calculations exercise the inverse theory, not a finite-mesh physical simulation.

## Proof inputs and provenance

The exact PDF, TeX, checker and table come from Math revision `54dc55ec02f04a206ce1ba0a3e6bc5d61f0c1f19`. The mathematical predecessor sources are from `e16bc1a8e31988f6aef1a7d145a7ac850b8afbaf`; the source bibliography still has its original private-repository locators, but public readers can consult these pinned copies:

- [G435–G436](dependencies/record-quotient.tex) gives the visible-rate law and equivalence for common spatial history. It uses the completed-history mark and mesh-index results of [carry-noise](dependencies/carry-noise.tex).
- [Nearest-lift transfer](dependencies/clock-transfer.tex) defines $H_0$ and commuting character sectors and proves the sector limit. [Five states and forward calls](dependencies/five-carry.tex) gives the bounded continuous insertion corollary.
- [Group comparison (original cited lines)](dependencies/group-comparison-excerpt.tex) and [defining Casimir (original excerpt)](dependencies/casimir-excerpt.tex) supply the group specifications and trace-metric normalization.
- [Deterministic short-transform predecessor](dependencies/short-transforms-excerpt.md) gives the frequency-hashing argument in the earlier finite-field setting; the present manuscript adapts it to inexact real measurements.

These are selected mathematical proof sources and quoted excerpts, not a standalone replay of the complete underlying arithmetic-to-physics program. Its earlier model assumptions and cited results remain explicit inputs. Original source blobs and source-line ranges are identified in the manifest. The publication is separate from the Born rule paper and its Lean verification.
