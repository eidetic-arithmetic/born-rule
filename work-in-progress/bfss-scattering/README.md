# BFSS scattering: finite size, threshold, and continuum coefficients

**Research drafts — December 2026.** From the Jason Gray mathematics programme. This collection consists of authored mathematical proof notes and the finite checks directly supporting the scattering thread. They are published in their original Markdown source format; there is no original typeset PDF or standalone Lean proof package for these notes.

## Main results and precise scope

| Start with | What the written argument establishes, subject to its stated hypotheses and inputs |
|---|---|
| [Asymptotic completeness](BFSS-Completeness.md#theorem-1-all-scattering-channels) | For each fixed finite undeformed relative BFSS size, incoming and outgoing channel maps are claimed to identify the orthogonal complement of point spectrum with the proper-partition free-center channel sum, including normalizable internal eigenstates and all sixteen supercharges. This is not a large-size limit. |
| [Threshold transforms](BFSS-Threshold-Transform.md#theorem-1-norm-comparison-on-all-open-channels) | Incoming and outgoing spectral transforms have a positive-power comparison with the same free energy-shell transform on every open channel, in angular operator norm with a wavelength-scale position weight. Constants may depend on total size. |
| [All-size four-point amplitude](BFSS-All-Size-Amplitude.md#theorem-1-all-binary-splitting-coefficients-and-all-massless-pair-amplitudes) | At each fixed finite $N$, leading massless two-particle compression $S_N^{(2)}(k)=1+ik^9\mathcal K_N+o_{\rm op}(k^9)$, with the full angular and longitudinal-label operator and absolute binary-tail normalizations. The paper compares the coefficient to the Einstein four-graviton tree and its charge continuation; it imports the threshold state and other analytic inputs. The remainder is not uniform in $N$. |
| [Continuum four-point coefficient](BFSS-Continuum-Angles.md#theorem-1-the-full-angular-limit) | After the low-energy limit at each fixed $N$, the normalized leading coefficient converges on the even subspace of $L^2(S^9)$ in Hilbert–Schmidt norm at rate $O(N^{-1})$ with the stated latitude isometries, spin factor and normalization. Eigenvalues on degree $\ell$ are $(15\pi/512)\ell!/(\ell+7)!$ for even degrees. This is an iterated limit, not the full scattering operator or a proof at fixed positive invariant energy. |
| [Size-three production](BFSS-Production-Norm.md#theorem-1-uniform-production-and-loss-of-elastic-probability) and [five-point comparison](BFSS-Einstein-Production.md#theorem-1-einstein-production-in-operator-norm) | At longitudinal size three, $1+2\to1+1+1$ amplitude has leading order $k^{27/2}$ in operator norm and breakup probability of order $k^{27}$. The gravity comparison imports classical local supersymmetry; [every binary partial wave](BFSS-Production-Positivity.md#theorem-1-a-lower-bound-on-the-production-probability) has a positive leading production coefficient under the stated assumptions. |
| [Five-particle gravity tree continuum](BFSS-Production-Continuum.md#theorem-1-all-labels-and-the-continuum-limit) | The normalized reconstructed tree, on the full positive longitudinal simplex including all angles, converges in Hilbert–Schmidt norm; the square converges in trace norm. The physical identification beyond size three is **open**, not implied by this tree limit. |

## Read the proofs in dependency order

The first analytic path passes through [cluster thresholds](BFSS-Cluster-Thresholds.md), [unequal separations](BFSS-Unequal-Separations.md), [uniform projection](BFSS-Uniform-Projection.md), [spectral type](BFSS-Spectral-Type.md), and [convex propagation](BFSS-Convex-Propagation.md), then completeness and the [real-energy infrared comparison](BFSS-Threshold-Boundary.md). The exterior coefficient path starts from [the physical binary tail](BFSS-Binary-Tails.md) and [binary collision reduction](BFSS-Binary-Collisions.md), [exterior charges](BFSS-Exterior-Charges.md), then the all-size amplitude and continuum angular comparison. The size-three production path additionally uses [weighted charge inversion](BFSS-Weighted-Charge.md), [matched breakup](BFSS-Matched-Breakup.md), [three-particle trace](BFSS-Triple-Trace.md), and [the production kernel](BFSS-Production-Kernel.md).

The linked supporting manuscripts and their transitive local proof references are included without changing their statements. The external [OpenAI unique-threshold-state theorem](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf) is a substantive input to the matrix arguments. Classical supergravity identities and further analytic hypotheses are specified in the individual notes.

## Verification and limits

These are written arguments for review, **not** peer-reviewed or formally verified mathematical results. The `checks/` scripts exercise finite algebra, normalizations, quadratures, and geometric identities, not the infinite-dimensional scattering limits. A new release check verified file identity and checked 847 intra-collection source-note references and anchors. No fresh execution of the finite scripts is claimed here. Run selected scripts from this directory with Python 3 and the stated dependencies NumPy, SciPy, and SymPy; e.g.:

```sh
python3 checks/check_bfss_continuum_angles.py
python3 checks/check_bfss_all_size_amplitude.py
python3 checks/check_bfss_completeness.py
```

The open physical problem is uniform control of the collision remainder at fixed positive invariant energy as $N\to\infty$ and identification of physical higher outgoing blocks at arbitrary longitudinal sizes. No general eleven-dimensional gravitational scattering theorem, relativistic nonperturbative field construction, or four-dimensional Yang–Mills mass gap follows from this collection.

[File checksums](SHA256SUMS) cover these original Markdown/check scripts and this guide. The separate original Born rule work and its Lean remain unchanged.
